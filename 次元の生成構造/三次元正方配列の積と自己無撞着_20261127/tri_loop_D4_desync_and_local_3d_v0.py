#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
本丸 D・Step D4 検証スクリプト v0（D2・D3-2 の「黒」に対するもう 1 手の切り分け）：

  [Part A] D2 の同期ロック解除テスト（内部時計の速度依存性・時間の遅れが出る条件はあるか）：
    (A1) 非摂動・有限振幅 ε スイープ (ε ∈ {0.06, 0.15, 0.22, 0.26, 0.28, 0.35, 0.50}) × φ_0 ∈ {0.0, 0.7}：
         P^3 自己駆動が H^2 P の引き込みに勝って位相同期が外れる臨界 ε_c があるか？
         また同期が外れた場合、φ_0=0.7 の方が φ_0=0.0 より遅れるか（1/cosh φ_0 に近づくか）？
    (A2) 直交する内側複素面 {6, 7}（背景 {4, 5} と独立な内側クロック）への粒子投入：
         背景と異なる内側位相面に粒子を置いたとき、同期ロックが外れるか？

  [Part B] D3-2 の完全グラフ打破（局所結合・非完全グラフによる 3 次元空間創発テスト）：
    (B1) 1 殻局所結合（和型）T_loc^(K) = Σ_{s=1}^K I^{⊗(s-1)} ⊗ O_8 ⊗ I^{⊗(K-s)} (K=1, 2, 3; N=8, 64, 512)：
         ハミング距離 1 のみを結ぶ非完全局所グラフの最短路距離 D_sp に対する MDS グラム行列スペクトルと d_eff。
    (B2) 64D (K=2) 局所結合 T_loc^(2) および混成 T_mix = (1-α) O_8^{⊗2} + α T_loc^(2) の純粋 Tri(T) 発展 (τ=0..20)：
         Tri の非線形更新によって局所結合グラフの実効次元 d_eff が 3 次元へ縮約するか、
         あるいは 7K 次元 / (N-1) 次元へ留まるか？
    (B3) O_8 内部の部分代数破れ (O_8 + λ H_4) を入れた多殻直積 (K=1, 2) の対数距離グラム行列：
         完全グラフの縮退を四元数部分代数 H_4 で破ったとき、3 次元空間が立ち上がるか？

厳守条件：
  - 状態更新系 Tri(T) は無改変・無パラメータ・乱数ゼロ・新規規格化ゼロ
  - 外部から 3D 格子・座標・ローレンツ因子を一切輸入しない
"""
import os
import time
import numpy as np
from bm_product_algebra_tables_v0 import make_mult_table
from tri_loop_large_crystal_v0 import tensor_prod_3d
from tri_loop_part6_scattering_chsh_v0 import build_H_and_M8, step_tri
from tri_loop_D1_relational_axes_readout_v0 import (
    extract_relation_matrices,
    make_probe_from_outer,
)
from tri_loop_D2_clock_dilation_and_W_separation_v0 import (
    build_boosted_outer,
    analyze_clock_step,
    wrap,
)
from tri_loop_D3_hp2_gravity_and_multishell_gram_v0 import (
    mds_gram_eigs,
    participation_ratio,
)


def make_probe_ortho_plane(A_out, M8, phase_shift=0.30):
    """
    背景が使う内側複素面 {4, 5} とは直交する {6, 7} 面に粒子を乗せた独立クロック候補プローブ。
    M8 の {4,5} ブロック構造を {6,7} ブロックへ移した内側テンソル P_in を構成する。
    """
    c, s = np.cos(phase_shift), np.sin(phase_shift)
    R = np.eye(8, dtype=np.float64)
    R[4, 4] = c; R[4, 5] = -s
    R[5, 4] = s; R[5, 5] = c
    M_rot = np.einsum("pa,abc->pbc", R, M8)
    # {4,5} <-> {6,7} の置換行列 Q
    Q = np.eye(8, dtype=np.float64)
    Q[4, 4] = 0; Q[5, 5] = 0; Q[6, 6] = 0; Q[7, 7] = 0
    Q[4, 6] = 1; Q[5, 7] = 1; Q[6, 4] = 1; Q[7, 5] = 1
    M_67 = np.einsum("ia,jb,kc,abc->ijk", Q, np.eye(8), Q, M_rot)
    P_in = np.zeros((8, 8, 8), dtype=np.float64)
    P_in[:, 2:4, :] = M_67[:, 0:2, :]
    P = tensor_prod_3d(A_out, P_in)
    n = float(np.linalg.norm(P))
    return P / n if n > 1e-15 else P


def extract_z67_matrix(U, O8):
    """直交面 {6, 7} 側の G_2 共変 8x8 関係行列 M_pr67"""
    U6 = U.reshape(8, 8, 8, 8, 8, 8)
    z_67 = (
        0.5 * (U6[:, 6, :, 2, :, 6] + U6[:, 7, :, 2, :, 7])
        + 1j * 0.5 * (U6[:, 7, :, 2, :, 6] - U6[:, 6, :, 2, :, 7])
    )
    return np.einsum("ADB,ACB->CD", O8, z_67) / 8.0


def build_identity_3d(n):
    """3 階単位テンソル I_3[i, j, k] = δ_{ij} δ_{jk} (対角埋め込み)"""
    I3 = np.zeros((n, n, n), dtype=np.float64)
    for i in range(n):
        I3[i, i, i] = 1.0
    return I3


def shortest_path_floyd(W):
    """対称非負辺重み行列 W から、非ゼロ辺の辺長 d_ij = W_max / W_ij による最短路距離行列を構成"""
    n = W.shape[0]
    w_max = float(np.max(W))
    INF = 1e12
    D = np.where(W > 1e-12, w_max / np.maximum(W, 1e-300), INF)
    np.fill_diagonal(D, 0.0)
    # 512 頂点でも vectorized Floyd-Warshall は ~0.2 秒
    for k in range(n):
        D = np.minimum(D, D[:, k:k + 1] + D[k:k + 1, :])
    return D


def graph_gram_summary(D):
    eigs = mds_gram_eigs(D)
    scale = max(float(np.max(np.abs(eigs))), 1e-30)
    pos = eigs[eigs > 1e-9 * scale]
    neg = eigs[eigs < -1e-9 * scale]
    zero = len(eigs) - len(pos) - len(neg)
    pr = participation_ratio(pos)
    top3 = float(np.sum(pos[:3]) / max(np.sum(pos), 1e-30))
    top5_s = ", ".join(f"{v:.3f}" for v in pos[:5])
    neg_s = ", ".join(f"{v:.3f}" for v in neg[-3:]) if len(neg) > 0 else "none"
    return len(pos), len(neg), zero, pr, top3, top5_s, neg_s


def symmetric_edge_W(T):
    """3 階テンソル T の全添字対称辺重み W_ij = sqrt((1/6) Σ_{perm} Σ_k T^2)"""
    W_sq = (
        np.sum(T ** 2, axis=2)
        + np.sum(T.transpose(1, 0, 2) ** 2, axis=2)
        + np.sum(T.transpose(0, 2, 1) ** 2, axis=2)
        + np.sum(T.transpose(2, 0, 1) ** 2, axis=2)
        + np.sum(T.transpose(1, 2, 0) ** 2, axis=2)
        + np.sum(T.transpose(2, 1, 0) ** 2, axis=2)
    ) / 6.0
    return np.sqrt(np.maximum(W_sq, 0.0))


def run():
    t0 = time.time()
    os.makedirs("results", exist_ok=True)
    lines = []

    def log(s=""):
        print(s, flush=True)
        lines.append(s)

    O8 = np.array(make_mult_table(8), dtype=np.float64)
    H, M8, _ = build_H_and_M8(O8)

    log("=" * 120)
    log("本丸 D・Step D4 検証 v0：[Part A] D2 同期ロック解除テスト / [Part B] D3-2 非完全・局所結合の 3 次元創発テスト")
    log("状態更新系 Tri(T) は無改変・無パラメータ・乱数ゼロ・新規規格化ゼロ")
    log("=" * 120)

    # =========================================================================
    # [Part A1] 有限振幅 ε スイープ（P^3 自己駆動による同期解除テスト）
    # =========================================================================
    log("\n" + "-" * 120)
    log("[Part A1] 非摂動・有限振幅 ε スイープ（φ_0 = 0.0 vs 0.7, τ = 0..60）：P^3 自己駆動で同期ロックが外れるか？")
    log("    ε   | φ_0 | ||M_bg||(60) | ||M_pr||(60) | δθ_0(0)->δθ_0(60)  | Δδθ_0(20..60) | max|Δδθ_step|(20..60) | 判定")
    log("-" * 120)

    eps_list = [0.06, 0.15, 0.22, 0.26, 0.28, 0.35, 0.50]
    for eps in eps_list:
        for phi0 in [0.0, 0.7]:
            A_out = build_boosted_outer(O8, phi0, "axis_weight")
            P = make_probe_from_outer(A_out, M8, phase_shift=0.30)
            U = (H + eps * P)
            U = U / np.linalg.norm(U)

            dth_hist = []
            last_bg = 0.0
            last_pr = 0.0
            for tau in range(61):
                Mb, Mp = extract_relation_matrices(U, O8)
                info = analyze_clock_step(Mb, Mp)
                dth_hist.append(info["dth_0"])
                last_bg = float(np.linalg.norm(Mb))
                last_pr = float(np.linalg.norm(Mp))
                if tau < 60:
                    U, _ = step_tri(U)

            if np.isfinite(dth_hist[60]) and np.isfinite(dth_hist[20]):
                drift = wrap(dth_hist[60] - dth_hist[20])
                step_diffs = [abs(wrap(dth_hist[k] - dth_hist[k - 1])) for k in range(21, 61)]
                max_sd = max(step_diffs)
            else:
                drift = np.nan
                max_sd = np.nan

            if last_bg < 1e-8:
                status = "背景崩壊 (BG->0)"
            elif last_pr < 1e-8:
                status = "粒子消滅 (PR->0)"
            elif np.isfinite(max_sd) and max_sd > 1e-3:
                status = "★非同期/ドリフト"
            else:
                status = "同期ロック"

            d0_s = f"{dth_hist[0]:+7.4f}" if np.isfinite(dth_hist[0]) else "    nan"
            d60_s = f"{dth_hist[60]:+7.4f}" if np.isfinite(dth_hist[60]) else "    nan"
            dr_s = f"{drift:+13.3e}" if np.isfinite(drift) else "          nan"
            ms_s = f"{max_sd:12.3e}" if np.isfinite(max_sd) else "         nan"
            log(f"  {eps:5.2f} | {phi0:3.1f} |   {last_bg:10.3e} |   {last_pr:10.3e} | {d0_s} -> {d60_s} | {dr_s} |          {ms_s} | {status}")

    # =========================================================================
    # [Part A2] 直交内側複素面 {6, 7}（独立クロック候補）テスト
    # =========================================================================
    log("\n" + "-" * 120)
    log("[Part A2] 直交内側複素面 {6, 7}（背景 {4, 5} と独立な内側クロック）への粒子投入（ε = 0.06, 0.30, 0.60, 0.90）")
    log("    ε   | φ_0 | ||M_bg45||(60) | ||M_pr67||(60) | δθ_67vs45(0)->(60) | Δδθ(20..60) | max|Δδθ_step| | 判定")
    log("-" * 120)

    for eps in [0.06, 0.30, 0.60, 0.90]:
        for phi0 in [0.0, 0.7]:
            A_out = build_boosted_outer(O8, phi0, "axis_weight")
            P67 = make_probe_ortho_plane(A_out, M8, phase_shift=0.30)
            U = (H + eps * P67)
            U = U / np.linalg.norm(U)

            dth_hist = []
            last_bg = 0.0
            last_p67 = 0.0
            for tau in range(61):
                Mb, _ = extract_relation_matrices(U, O8)
                Mp67 = extract_z67_matrix(U, O8)
                z_b = Mb[0, 0]
                z_p = Mp67[0, 0]
                dth = float(np.angle(z_p * np.conj(z_b))) if (abs(z_p) > 1e-30 and abs(z_b) > 1e-30) else np.nan
                dth_hist.append(dth)
                last_bg = float(np.linalg.norm(Mb))
                last_p67 = float(np.linalg.norm(Mp67))
                if tau < 60:
                    U, _ = step_tri(U)

            if np.isfinite(dth_hist[60]) and np.isfinite(dth_hist[20]):
                drift = wrap(dth_hist[60] - dth_hist[20])
                step_diffs = [abs(wrap(dth_hist[k] - dth_hist[k - 1])) for k in range(21, 61)]
                max_sd = max(step_diffs)
            else:
                drift, max_sd = np.nan, np.nan

            if last_p67 < 1e-8:
                status = "粒子消滅 (P67->0)"
            elif last_bg < 1e-8:
                status = "背景崩壊 (BG->0)"
            elif np.isfinite(max_sd) and max_sd > 1e-3:
                status = "★独立振動 (非同期)"
            else:
                status = "同期ロック"

            d0_s = f"{dth_hist[0]:+7.4f}" if np.isfinite(dth_hist[0]) else "    nan"
            d60_s = f"{dth_hist[60]:+7.4f}" if np.isfinite(dth_hist[60]) else "    nan"
            dr_s = f"{drift:+11.3e}" if np.isfinite(drift) else "        nan"
            ms_s = f"{max_sd:11.3e}" if np.isfinite(max_sd) else "        nan"
            log(f"  {eps:5.2f} | {phi0:3.1f} |     {last_bg:10.3e} |     {last_p67:10.3e} | {d0_s} -> {d60_s} | {dr_s} |   {ms_s} | {status}")

    # =========================================================================
    # [Part B1] 1 殻局所結合（和型）T_loc^(K) (K = 1, 2, 3; N = 8, 64, 512)
    # =========================================================================
    log("\n" + "-" * 120)
    log("[Part B1] 1 殻局所結合（和型・非完全グラフ）T_loc^(K) = Σ_s I^{⊗(s-1)} ⊗ O_8 ⊗ I^{⊗(K-s)} (K=1,2,3)")
    log("  ハミング距離 1 のみを結ぶ局所グラフの最短路距離 D_sp に対する MDS グラム行列")
    log("   K |   N | (pos, neg, zero) |  d_eff (PR) | top+3/sum(+) | top+5 固有値 | min- 固有値")
    log("-" * 120)

    # K 殻ハミンググラフ（各殻 8 頂点の完全グラフのカルテシアン積 = Hamming graph H(K, 8)）の最短路距離は
    # 厳密にハミング距離 d_H(I, J) に一致する（K=1, 2 はテンソル直接構成と一致確認、K=3 は 512 頂点）
    I8_3 = build_identity_3d(8)
    T_loc_2 = tensor_prod_3d(O8, I8_3) + tensor_prod_3d(I8_3, O8)
    W_loc_2 = symmetric_edge_W(T_loc_2)
    D_sp_2_direct = shortest_path_floyd(W_loc_2)

    for K in [1, 2, 3]:
        N = 8 ** K
        # 頂点インデックスを base-8 座標へ展開してハミング距離行列を厳密構成
        coords = np.zeros((N, K), dtype=np.int32)
        idx = np.arange(N)
        for s in range(K):
            coords[:, s] = (idx // (8 ** s)) % 8
        D_ham = np.zeros((N, N), dtype=np.float64)
        for s in range(K):
            D_ham += (coords[:, s:s + 1] != coords[None, :, s]).astype(np.float64)
        if K == 2:
            # 直接構成 D_sp_2_direct との一致検算
            # 正規化倍率を合わせる（非ゼロ最小距離で割る）
            scale2 = float(D_sp_2_direct[0, 1])
            err_h = float(np.max(np.abs(D_sp_2_direct / scale2 - D_ham)))
            log(f"  [検算] K=2 直接構成 T_loc^(2) 最短路距離 vs ハミング距離 d_H の最大誤差 = {err_h:.3e}")

        npos, nneg, nzero, pr, top3, top5_s, neg_s = graph_gram_summary(D_ham)
        log(f"  {K:2d} | {N:3d} | ({npos:3d}, {nneg:3d}, {nzero:3d}) | {pr:11.3f} |    {top3:9.5f} | [{top5_s}] | [{neg_s}]")

    # =========================================================================
    # [Part B2] 64D (K=2) 局所結合 T_loc^(2) および混成の純粋 Tri(T) 発展 (τ = 0..20)
    # =========================================================================
    log("\n" + "-" * 120)
    log("[Part B2] 64D (K=2) 局所結合 T_loc^(2) と混成 (1-α) O_8^{⊗2} + α T_loc^(2) の純粋 Tri(T) 発展（τ = 0, 1, 5, 20）")
    log("  ※完全グラフから外した局所結合が Tri 発展で 3 次元空間へ縮約するかを検証")
    log("-" * 120)

    O8_2 = tensor_prod_3d(O8, O8)
    O8_2_n = O8_2 / np.linalg.norm(O8_2)
    T_loc_2_n = T_loc_2 / np.linalg.norm(T_loc_2)

    for label, T0 in [
        ("純粋局所結合 T_loc^(2) (α=1.0)", T_loc_2_n.copy()),
        ("混成 50/50 (α=0.5)", (0.5 * O8_2_n + 0.5 * T_loc_2_n)),
        ("弱局所混成 (α=0.2)", (0.8 * O8_2_n + 0.2 * T_loc_2_n)),
    ]:
        log(f"\n  --- {label} ---")
        log("   τ | nz_edges/2016 | 距離種 | (pos, neg, zero) |  d_eff (PR) | top+3/sum(+) | top+5 固有値 | min- 固有値")
        T = T0 / np.linalg.norm(T0)
        for tau in range(21):
            if tau in (0, 1, 5, 20):
                W = symmetric_edge_W(T)
                nz = int(np.sum(W[np.triu_indices(64, 1)] > 1e-12))
                if nz == 2016:
                    w_max = float(np.max(W))
                    D = -np.log(np.maximum(W / w_max, 1e-300))
                    np.fill_diagonal(D, 0.0)
                    dtype = "対数D "
                else:
                    D = shortest_path_floyd(W)
                    dtype = "最短路"
                npos, nneg, nzero, pr, top3, top5_s, neg_s = graph_gram_summary(D)
                log(f"  {tau:2d} | {nz:4d} / 2016   | {dtype} | ({npos:3d}, {nneg:3d}, {nzero:3d}) | {pr:11.3f} |    {top3:9.5f} | [{top5_s}] | [{neg_s}]")
            if tau < 20:
                T, norm_t = step_tri(T)
                if norm_t < 1e-30:
                    log(f"  τ={tau+1}: ||Tri(T)|| -> 0（消滅）")
                    break

    # =========================================================================
    # [Part B3] O_8 内部の部分代数破れ (O_8 + λ H_4) を入れた多殻直積 (K=1, 2)
    # =========================================================================
    log("\n" + "-" * 120)
    log("[Part B3] 四元数部分代数破れ O_8(λ) = O_8 + λ H_4（λ = 0.5）を入れた 1 殻 (N=8)・2 殻 (N=64) の対数距離グラム行列")
    log("  ケース                       |   N | (pos, neg, zero) |  d_eff (PR) | top+3/sum(+) | top+5 固有値 | min- 固有値")
    log("-" * 120)

    H4 = np.zeros((8, 8, 8), dtype=np.float64)
    for a in range(4):
        for c in range(4):
            for b in range(4):
                H4[a, c, b] = O8[a, c, b]
    O8_h4 = O8 + 0.5 * H4
    O8_h4 = O8_h4 / np.linalg.norm(O8_h4)
    W_h4_1 = symmetric_edge_W(O8_h4)
    D_h4_1 = -np.log(np.maximum(W_h4_1 / np.max(W_h4_1), 1e-300))
    np.fill_diagonal(D_h4_1, 0.0)
    npos, nneg, nzero, pr, top3, top5_s, neg_s = graph_gram_summary(D_h4_1)
    log(f"  K=1: O_8 + 0.5 H_4 (τ=0)     |   8 | ({npos:3d}, {nneg:3d}, {nzero:3d}) | {pr:11.3f} |    {top3:9.5f} | [{top5_s}] | [{neg_s}]")

    T_h4_2 = tensor_prod_3d(O8_h4, O8_h4)
    T_h4_2 = T_h4_2 / np.linalg.norm(T_h4_2)
    for tau in range(11):
        if tau in (0, 5, 10):
            W2 = symmetric_edge_W(T_h4_2)
            D2 = -np.log(np.maximum(W2 / np.max(W2), 1e-300))
            np.fill_diagonal(D2, 0.0)
            npos, nneg, nzero, pr, top3, top5_s, neg_s = graph_gram_summary(D2)
            log(f"  K=2: (O_8+0.5 H_4)^⊗2 (τ={tau:2d}) |  64 | ({npos:3d}, {nneg:3d}, {nzero:3d}) | {pr:11.3f} |    {top3:9.5f} | [{top5_s}] | [{neg_s}]")
        if tau < 10:
            T_h4_2, _ = step_tri(T_h4_2)

    log(f"\nElapsed: {time.time() - t0:.2f} s")
    out_path = "results/tri_loop_D4_desync_and_local_3d_v0.txt"
    with open(out_path, "w", encoding="utf-8") as f:
        f.write("\n".join(lines) + "\n")
    log(f"Saved log to {out_path}")


if __name__ == "__main__":
    run()
