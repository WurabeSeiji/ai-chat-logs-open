#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
本丸 D・Step D5 検証スクリプト v0：
厳密再現・保存済みの解凍・多段相転移状態（results/tri_loop_n64_tau10000_case2_exact_states.npz）
を初期値として用い、凍結相（第 1 層 τ=0）vs 解凍スカスカ相（第 2 層 τ=100、第 3 層 τ=1000, 5000、
第 4 層 τ=6541, 10000）における時空・因果伝播・局所時計構造を比較検証する。

厳守条件：
  - 状態更新は元のフル 64×64×64 tri_prod_fast を 1 文字も変えずそのまま使用（圧縮禁止）
  - 乱数ゼロ、新規規格化ゼロ、外部 3D 座標・ローレンツ因子の輸入ゼロ
  - 入力データ：results/tri_loop_n64_tau10000_case2_exact_states.npz（元ログと全桁一致確認済み）

検証項目：
  [計測 1] 相転移ステージ別（τ = 0, 100, 1000, 5000, 6541, 10000）の空間次元・距離幾何・ローレンツ符号：
           活性頂点グラフの対称辺重み W_ij から、対数距離 D_log と最短路距離 D_sp の
           MDS グラム行列固有値 (pos, neg, zero)、実効次元 d_eff (PR)、top+3 占有率、
           三角不等式充足率を計測し、解凍で低次元（特に 3 次元）へ縮約するかを判定する。
  [計測 2] 第 4 層（τ = 10000）3 軸凝縮の代数構造（{2, 4, 7} が八元数積で閉じるか）と
           各ステージの外側・内側 SVD 構造。
  [計測 3] 解凍スカスカ相（第 3 層 τ=1000 動的相、第 4 層 τ=10000 安定相）への微小局所摂動
           （ε = 1e-4, フル 64×64×64 厳密発展 τ_pert = 0..40）：
           復元力（減衰 / 共存 / 破壊）および摂動源からのグラフ距離ごとの応答伝播（因果フロント）。
  [計測 4] 解凍スカスカ相における 2 局所領域の応答振動数・位相進み比較（D2 同期ロック解除の再検証）。
"""
import os
import time
import numpy as np
from bm_product_algebra_tables_v0 import make_mult_table
from tri_loop_large_crystal_v0 import tri_prod_fast, proj_dist


def step_tri_exact(U):
    """元の tri_loop_n64_tau10000_sweep_v0.py と完全同一のフル 64×64×64 更新"""
    P = tri_prod_fast(U)
    nrm = float(np.linalg.norm(P))
    if nrm < 1e-15:
        return np.zeros_like(U), 0.0
    return P / nrm, nrm


def mds_gram_eigs(D):
    n = D.shape[0]
    D2 = D ** 2
    J = np.eye(n) - np.ones((n, n)) / n
    B = -0.5 * (J @ D2 @ J)
    B = 0.5 * (B + B.T)
    return np.linalg.eigvalsh(B)[::-1]


def participation_ratio(pos_eigs):
    if len(pos_eigs) == 0:
        return 0.0
    s1 = float(np.sum(pos_eigs))
    s2 = float(np.sum(pos_eigs ** 2))
    return (s1 * s1) / max(s2, 1e-300)


def triangle_ineq_rate(D):
    """全 3 頂点組 (i, j, k) に対する三角不等式 D[i,k] <= D[i,j] + D[j,k] + 1e-12 の充足率"""
    n = D.shape[0]
    if n < 3:
        return 1.0
    ok = 0
    tot = 0
    for i in range(n):
        for j in range(n):
            if j == i:
                continue
            for k in range(j + 1, n):
                if k == i:
                    continue
                tot += 1
                if D[j, k] <= D[j, i] + D[i, k] + 1e-12:
                    ok += 1
    return ok / max(tot, 1)


def shortest_path_floyd(W, tol=1e-7):
    n = W.shape[0]
    w_max = float(np.max(W))
    INF = 1e12
    D = np.where(W > tol * w_max, w_max / np.maximum(W, 1e-300), INF)
    np.fill_diagonal(D, 0.0)
    for k in range(n):
        D = np.minimum(D, D[:, k:k + 1] + D[k:k + 1, :])
    return D


def extract_active_graph(U, mode="state_i", tol=1e-5):
    """
    フル 64×64×64 テンソル U から活性頂点集合と対称辺重み行列 W_ij を抽出する。
      mode == "state_i": 軸 0 (i) の活性頂点のみ (14〜16 頂点), W_sq[i,k] = Σ_j U[i,j,k]^2 (対称化)
      mode == "all":     3 軸いずれかで活性な全頂点 (22〜32 頂点), 全 6 順列対称辺重み
    """
    N = U.shape[0]
    act_i = np.linalg.norm(U.reshape(N, -1), axis=1)
    act_j = np.linalg.norm(U.transpose(1, 0, 2).reshape(N, -1), axis=1)
    act_k = np.linalg.norm(U.transpose(2, 0, 1).reshape(N, -1), axis=1)

    if mode == "state_i":
        idx = np.where(act_i > tol)[0]
        T_sub = U[np.ix_(idx, np.arange(N), idx)]
        W_sq = np.sum(T_sub ** 2, axis=1)
        W = np.sqrt(np.maximum(0.5 * (W_sq + W_sq.T), 0.0))
    elif mode == "all":
        idx = np.where((act_i > tol) | (act_j > tol) | (act_k > tol))[0]
        T_sub = U[np.ix_(idx, idx, idx)]
        W_sq = (
            np.sum(T_sub ** 2, axis=2)
            + np.sum(T_sub.transpose(1, 0, 2) ** 2, axis=2)
            + np.sum(T_sub.transpose(0, 2, 1) ** 2, axis=2)
            + np.sum(T_sub.transpose(2, 0, 1) ** 2, axis=2)
            + np.sum(T_sub.transpose(1, 2, 0) ** 2, axis=2)
            + np.sum(T_sub.transpose(2, 1, 0) ** 2, axis=2)
        ) / 6.0
        W = np.sqrt(np.maximum(W_sq, 0.0))
    else:
        raise ValueError(mode)
    return idx, W


def summarize_distance_matrix(D):
    if np.any(D > 1e11):
        return "非連結", 0, 0, 0, 0.0, 0.0, 0.0, "", ""
    eigs = mds_gram_eigs(D)
    scale = max(float(np.max(np.abs(eigs))), 1e-30)
    pos = eigs[eigs > 1e-9 * scale]
    neg = eigs[eigs < -1e-9 * scale]
    zero = len(eigs) - len(pos) - len(neg)
    pr = participation_ratio(pos)
    top3 = float(np.sum(pos[:3]) / max(np.sum(pos), 1e-30))
    tri_ok = triangle_ineq_rate(D)
    top5_s = ", ".join(f"{v:.3f}" for v in pos[:5])
    neg_s = ", ".join(f"{v:.3f}" for v in neg[-3:]) if len(neg) > 0 else "none"
    return "連結", len(pos), len(neg), zero, pr, top3, tri_ok, top5_s, neg_s


def run():
    t0 = time.time()
    os.makedirs("results", exist_ok=True)
    lines = []

    def log(s=""):
        print(s, flush=True)
        lines.append(s)

    npz_path = "results/tri_loop_n64_tau10000_case2_exact_states.npz"
    if not os.path.exists(npz_path):
        raise FileNotFoundError(f"Required exact state file not found: {npz_path}")

    data = np.load(npz_path)
    O8 = np.array(make_mult_table(8), dtype=np.float64)

    taus = [0, 100, 1000, 5000, 6541, 10000]
    stage_names = {
        0: "第1層 (過冷却凍結)",
        100: "第2層 (解凍バースト)",
        1000: "第3層 (スカスカ動的)",
        5000: "第3層終盤 (rank4萌芽)",
        6541: "第4層遷移直後",
        10000: "第4層 (3軸凝縮安定)",
    }

    log("=" * 124)
    log("本丸 D・Step D5 検証 v0：厳密再現した解凍・多段相転移状態（Case 2, フル 64×64×64）の時空・因果伝播・時計検証")
    log(f"入力データ: {npz_path}（元ログと全桁一致確認済み、乱数ゼロ、Tri 無改変）")
    log("=" * 124)

    # =========================================================================
    # [計測 1] 相転移ステージ別の空間次元・距離幾何・ローレンツ符号
    # =========================================================================
    for mode, mlabel in [("state_i", "状態側頂点グラフ (軸 i 活性)"), ("all", "全活性頂点グラフ (i, j, k 和集合)")]:
        log("\n" + "-" * 124)
        log(f"[計測 1-{mode}] {mlabel} における距離幾何・実効次元 d_eff・負固有値（ローレンツ符号）の相転移推移")
        log("   τ    | ステージ             | n_v | nz辺/全辺   | 距離種 | (pos,neg,0) | d_eff(PR) | top+3/sum+ | 三角不等式 | top+5 / min-")
        log("-" * 124)

        for tau in taus:
            U = data[f"U_tau{tau}"]
            idx, W = extract_active_graph(U, mode=mode, tol=1e-5)
            nv = len(idx)
            tot_pairs = nv * (nv - 1) // 2
            w_max = float(np.max(W)) if nv > 0 else 0.0
            nz_e = int(np.sum(W[np.triu_indices(nv, 1)] > 1e-7 * w_max))

            # (a) 対数距離 D_log（全辺非ゼロのとき、または最大距離キャップなしの厳密対数）
            if nz_e == tot_pairs and nv >= 3:
                D_log = -np.log(np.maximum(W / w_max, 1e-300))
                np.fill_diagonal(D_log, 0.0)
                st, np_, nn_, nz_, pr, t3, tri, tp5, mn = summarize_distance_matrix(D_log)
                log(f"  {tau:5d} | {stage_names[tau]:18s} | {nv:3d} | {nz_e:4d}/{tot_pairs:4d} | 対数D  | ({np_:2d},{nn_:2d},{nz_:2d}) | "
                    f"{pr:9.3f} |    {t3:7.4f} |    {tri:7.4f} | [{tp5}] / [{mn}]")

            # (b) 最短路距離 D_sp（疎グラフのホップ・逆重み距離）
            D_sp = shortest_path_floyd(W, tol=1e-7)
            st, np_, nn_, nz_, pr, t3, tri, tp5, mn = summarize_distance_matrix(D_sp)
            if st == "非連結":
                log(f"  {tau:5d} | {stage_names[tau]:18s} | {nv:3d} | {nz_e:4d}/{tot_pairs:4d} | 最短路 | 非連結グラフ")
            else:
                log(f"  {tau:5d} | {stage_names[tau]:18s} | {nv:3d} | {nz_e:4d}/{tot_pairs:4d} | 最短路 | ({np_:2d},{nn_:2d},{nz_:2d}) | "
                    f"{pr:9.3f} |    {t3:7.4f} |    {tri:7.4f} | [{tp5}] / [{mn}]")

    # =========================================================================
    # [計測 2] 第 4 層 (τ=10000) 3 軸凝縮 {2, 4, 7} の八元数代数チェック
    # =========================================================================
    log("\n" + "-" * 124)
    log("[計測 2] 第 4 層 (τ=10000) 3 軸凝縮の代数構造確認（{2, 4, 7} が八元数積表 O_8 で四元数閉包するか）")
    log("-" * 124)
    U_fin = data["U_tau10000"]
    U_abs2_6 = (np.abs(U_fin) ** 2).reshape(8, 8, 8, 8, 8, 8)
    eA = (
        np.sum(U_abs2_6, axis=(1, 2, 3, 4, 5))
        + np.sum(U_abs2_6, axis=(0, 1, 3, 4, 5))
        + np.sum(U_abs2_6, axis=(0, 1, 2, 3, 5))
    ) / 3.0
    top3_axes = np.argsort(eA)[::-1][:3].tolist()
    a1, a2, a3 = top3_axes
    prod_12 = O8[a1, a2, :]
    prod_ax = int(np.argmax(np.abs(prod_12)))
    prod_sgn = float(prod_12[prod_ax])
    is_fano = (prod_ax == a3)
    log(f"  上位 3 軸: {top3_axes} (エネルギー計 = {sum(eA[k] for k in top3_axes):.5f})")
    log(f"  O_8 積確認: e_{a1} * e_{a2} = {prod_sgn:+.0f} * e_{prod_ax}  ->  第 3 位軸 e_{a3} と一致か（ファノ直線・四元数閉包）: {is_fano}")

    # =========================================================================
    # [計測 3 & 4] 解凍スカスカ相 (τ=1000 動的相, τ=10000 安定相) への局所摂動：
    #              復元力・距離別因果伝播・2 局所領域の応答速度/位相比較
    # =========================================================================
    log("\n" + "-" * 124)
    log("[計測 3 & 4] 解凍スカスカ相（τ=1000 動的相・τ=10000 安定相）への微小局所摂動 (ε = 1e-4, フル 64^3 厳密発展)")
    log("-" * 124)

    eps_p = 1e-4
    n_pert_steps = 40

    for base_tau in [1000, 10000]:
        U_bg0 = data[f"U_tau{base_tau}"].copy()
        idx_i, W_i = extract_active_graph(U_bg0, mode="state_i", tol=1e-5)
        D_sp = shortest_path_floyd(W_i, tol=1e-7)

        # 摂動源頂点 v_src: 活性状態頂点の中でエネルギー最大の頂点
        node_e = np.array([float(np.sum(U_bg0[v, :, :] ** 2)) for v in idx_i])
        src_local = int(np.argmax(node_e))
        v_src = int(idx_i[src_local])

        # 最も遠い頂点 v_far（最短路距離最大）
        far_local = int(np.argmax(D_sp[src_local]))
        v_far = int(idx_i[far_local])
        # 中間距離の頂点 v_mid
        order_d = np.argsort(D_sp[src_local])
        mid_local = int(order_d[len(order_d) // 2])
        v_mid = int(idx_i[mid_local])

        log(f"\n  === 背景: U_tau{base_tau} ({stage_names[base_tau]}) ===")
        log(f"  活性状態頂点数 = {len(idx_i)}, 摂動源 v_src={v_src} (E={node_e[src_local]:.4f}), "
            f"中間 v_mid={v_mid} (d={D_sp[src_local, mid_local]:.3f}), 最遠 v_far={v_far} (d={D_sp[src_local, far_local]:.3f})")

        # 摂動テンソル dP: v_src の最大成分位置 (v_src, j_max, k_max) にのみ +eps_p を加える（乱数ゼロ）
        slice_src = np.abs(U_bg0[v_src, :, :])
        j_max, k_max = np.unravel_index(int(np.argmax(slice_src)), slice_src.shape)
        U_p0 = U_bg0.copy()
        U_p0[v_src, j_max, k_max] += eps_p
        U_p0 /= float(np.linalg.norm(U_p0))

        # 無摂動対照と摂動軌道を並行発展（フル 64×64×64 無改変）
        U_b = U_bg0.copy()
        U_p = U_p0.copy()

        log("  step | ||δU||_F   | d_proj(p,b) | R(v_src)   | R(v_mid)   | R(v_far)   | 比 R_far/R_src | cos(δU_src,δU_far)")
        check_s = [0, 1, 2, 3, 5, 10, 20, 30, 40]
        r_src_hist = []
        r_far_hist = []
        for s in range(n_pert_steps + 1):
            # 全体符号の整合（射影距離と同じく内積 >= 0 側で差分を取る）
            sgn = 1.0 if float(np.sum(U_p * U_b)) >= 0.0 else -1.0
            dU = sgn * U_p - U_b
            n_dU = float(np.linalg.norm(dU))
            dp = proj_dist(U_p, U_b)

            # 頂点ごとの応答ノルム R(v) = ||dU[v, :, :]||_F
            R_src = float(np.linalg.norm(dU[v_src, :, :]))
            R_mid = float(np.linalg.norm(dU[v_mid, :, :]))
            R_far = float(np.linalg.norm(dU[v_far, :, :]))
            r_src_hist.append(R_src)
            r_far_hist.append(R_far)

            # 2 局所領域 (v_src vs v_far) の応答パターンの余弦相関（同期ロック vs 独立応答の指標）
            u_s = dU[v_src, :, :].ravel()
            u_f = dU[v_far, :, :].ravel()
            cos_sf = float(np.dot(u_s, u_f) / max(np.linalg.norm(u_s) * np.linalg.norm(u_f), 1e-300))

            if s in check_s:
                ratio_fs = R_far / max(R_src, 1e-300)
                log(f"    {s:2d} | {n_dU:10.3e} |   {dp:9.3e} | {R_src:10.3e} | {R_mid:10.3e} | {R_far:10.3e} |    {ratio_fs:11.4f} |      {cos_sf:+10.5f}")

            if s < n_pert_steps:
                U_b, _ = step_tri_exact(U_b)
                U_p, _ = step_tri_exact(U_p)

        # 2 局所領域（v_src と v_far）の成長率比較（step 1..20 の平均対数成長率 λ_src vs λ_far）
        if r_src_hist[1] > 1e-30 and r_src_hist[20] > 1e-30 and r_far_hist[1] > 1e-30 and r_far_hist[20] > 1e-30:
            lam_src = np.log(r_src_hist[20] / r_src_hist[1]) / 19.0
            lam_far = np.log(r_far_hist[20] / r_far_hist[1]) / 19.0
            log(f"  [成長率比較 step 1->20] λ_src = {lam_src:+.5f}/step, λ_far = {lam_far:+.5f}/step, 差 = {lam_far - lam_src:+.5f}")

    log(f"\nElapsed: {time.time() - t0:.2f} s")
    out_path = "results/tri_loop_D5_thawed_phase_spacetime_readout_v0.txt"
    with open(out_path, "w", encoding="utf-8") as f:
        f.write("\n".join(lines) + "\n")
    log(f"Saved log to {out_path}")


if __name__ == "__main__":
    run()
