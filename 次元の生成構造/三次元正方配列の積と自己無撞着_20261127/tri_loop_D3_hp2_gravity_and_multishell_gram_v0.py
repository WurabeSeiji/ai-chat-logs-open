#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
本丸 D・Step D3 検証スクリプト v0：
  [Part 1] Tri(H + ε P) = T_0 + ε T_1(H^2 P) + ε^2 T_2(H P^2) + ε^3 T_3(P^3) の厳密分離と、
           2 次交差項 H P^2 による背景ゲージ歪み（振幅側 g_00 と空間 7 軸 g_ij：11/30 課題 P21）の検証。
  [Part 2] 多殻 H_K = O_8^{⊗K} ⊗ M_8 (K=1, 2, 3; 状態側頂点数 N=16, 128, 1024) および
           粒子摂動入り 64D 状態 (τ=40) の対数距離行列 D_ij = -ln(W_ij / W_max) に対する
           中心化 MDS グラム行列 B = -0.5 J D^2 J の固有値スペクトル（ローレンツ符号と実効次元）の検証。

設計書：思考実験_本丸D_時空xyzt読出し設計_20261203.md (§5 Step D3)
厳守条件：
  - 状態更新系 Tri(T) は無改変・無パラメータ・乱数ゼロ・新規規格化ゼロ
  - G_2 共変 8x8 関係行列 M_bg, M_pr を使用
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
    make_axis_outer,
    tri_raw,
)
from tri_loop_D2_clock_dilation_and_W_separation_v0 import build_boosted_outer


def decompose_tri_orders(H, P):
    """
    Tri(H + ε P) = T_0 + ε T_1 + ε^2 T_2 + ε^3 T_3 の厳密多項式分離（誤差 ~ 1e-15）。
      T_0 = Tri(H)
      T_3 = Tri(P)
      T_2 = 0.5 * (Tri(H + P) + Tri(H - P)) - T_0   (= H P^2 + P H P + P^2 H)
      T_1 = 0.5 * (Tri(H + P) - Tri(H - P)) - T_3   (= H^2 P + H P H + P H^2)
    """
    T0 = tri_raw(H)
    T3 = tri_raw(P)
    Tp = tri_raw(H + P)
    Tm = tri_raw(H - P)
    T2 = 0.5 * (Tp + Tm) - T0
    T1 = 0.5 * (Tp - Tm) - T3
    # 偏極検算: ε=0.25 で厳密一致を確認
    eps_chk = 0.25
    lhs = tri_raw(H + eps_chk * P)
    rhs = T0 + eps_chk * T1 + (eps_chk ** 2) * T2 + (eps_chk ** 3) * T3
    err = float(np.max(np.abs(lhs - rhs)))
    assert err < 1e-12, f"Order decomposition check failed: {err}"
    return T0, T1, T2, T3, err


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


def extract_state_vertex_W(T):
    """
    64D テンソル T の軸 0 活性頂点（状態側 16 頂点）間の関係強度行列 W_ij を抽出する。
      W_ij = sqrt(sum_k T[i, k, j]^2)  (i, j ∈ active_i; 対称化)
    """
    N = T.shape[0]
    act_i = np.linalg.norm(T.reshape(N, -1), axis=1)
    idx_i = np.where(act_i > 1e-12)[0]
    T_ii = T[np.ix_(idx_i, np.arange(N), idx_i)]  # (n_act, N, n_act)
    W_sq = np.sum(T_ii ** 2, axis=1)              # (n_act, n_act)
    W_sym = np.sqrt(np.maximum(0.5 * (W_sq + W_sq.T), 0.0))
    return idx_i, W_sym


def build_multishell_state_W(O8, M8, K):
    """
    多殻真空 H_K = O_8^{⊗K} ⊗ M_8 の状態側頂点（N_state = 2 * 8^K）間の関係強度行列 W^(K) を
    直積構造から厳密構成する（K=1: 16, K=2: 128, K=3: 1024 頂点）。

    根拠：H_K[I, a; J, b; L, c] = (∏_{s=1}^K O8[i_s, j_s, l_s]) * M8[a, b, c]
    状態側頂点 (I, a) と (L, c) の間の関係強度 2 乗は：
      W_sq[(I,a), (L,c)] = Σ_{J, b} H_K[I, a; J, b; L, c]^2
                         = (∏_{s=1}^K Σ_{j_s} O8[i_s, j_s, l_s]^2) * (Σ_b M8[a, b, c]^2)
    ここで O8 は全 (i, l) に対して Σ_j O8[i, j, l]^2 = 1（厳密確認する）である！
    よって、まず K=1 で直接 64D テンソルから計算した W と一致することを機械精度で検証し、
    さらに「殻間減衰・結合差」がない純粋直積と、殻ごとの重み付き（または摂動付き）の両方を調べる。
    """
    # O8 の Σ_j O8[i, j, l]^2 を確認
    W_O8_sq = np.sum(O8 ** 2, axis=1)  # (8, 8)
    # M8 の活性状態側頂点 a ∈ {4, 5}（build_H_and_M8 の構造）
    act_m = np.where(np.linalg.norm(M8.reshape(8, -1), axis=1) > 1e-12)[0]
    W_M8_sq = np.sum(M8[np.ix_(act_m, np.arange(8), act_m)] ** 2, axis=1)  # (n_m, n_m)

    # 直積 W_sq^(K) = W_O8_sq^{⊗K} ⊗ W_M8_sq
    W_out_sq = W_O8_sq.copy()
    for _ in range(K - 1):
        W_out_sq = np.kron(W_out_sq, W_O8_sq)
    W_sq = np.kron(W_out_sq, W_M8_sq)
    W = np.sqrt(np.maximum(0.5 * (W_sq + W_sq.T), 0.0))
    return W, W_O8_sq, W_M8_sq


def run():
    t0 = time.time()
    os.makedirs("results", exist_ok=True)
    lines = []

    def log(s=""):
        print(s, flush=True)
        lines.append(s)

    O8 = np.array(make_mult_table(8), dtype=np.float64)
    H, M8, _ = build_H_and_M8(O8)
    Mb_H, _ = extract_relation_matrices(H, O8)
    R0_bg0 = float(abs(Mb_H[0, 0]))

    log("=" * 120)
    log("本丸 D・Step D3 検証 v0：[Part 1] HP^2 重力歪み (g_00, g_ij) 厳密分離 / [Part 2] 多殻対数距離グラム行列スペクトル")
    log("状態更新系 Tri(T) は無改変・無パラメータ・乱数ゼロ・新規規格化ゼロ")
    log("=" * 120)

    # =========================================================================
    # [Part 1] Tri(H + ε P) = T_0 + ε T_1(H^2 P) + ε^2 T_2(H P^2) + ε^3 T_3(P^3)
    # =========================================================================
    log("\n" + "-" * 120)
    log("[Part 1] 1 次項 H^2 P・2 次項 H P^2 の厳密分離と背景ゲージ歪み（振幅側 g_00 および 空間 7 軸 g_ij）")
    log("-" * 120)

    D0 = np.zeros((8, 8, 8)); D0[0, 0, 0] = 1.0
    H4 = np.zeros((8, 8, 8))
    for a in range(4):
        for c in range(4):
            for b in range(4):
                H4[a, c, b] = O8[a, c, b]
    A_null4 = np.zeros((8, 8, 8))
    A_null4[:, 0, :] = np.sqrt(3.0) * O8[:, 0, :]
    A_null4[:, 1, :] = 1.0 * O8[:, 1, :]
    A_null4[:, 2, :] = 1.0 * O8[:, 2, :]
    A_null4[:, 3, :] = 1.0 * O8[:, 3, :]

    probes = [
        ("P4: 静止スカラー (δ_000)", make_probe_from_outer(D0, M8, 0.30)),
        ("P5: 四元数局在 (H_4)", make_probe_from_outer(H4, M8, 0.30)),
        ("Null4: 4D光円錐 (t²=x²)", make_probe_from_outer(A_null4, M8, 0.30)),
        ("Boost(φ=0.0): e_0 のみ", make_probe_from_outer(build_boosted_outer(O8, 0.0, "axis_weight"), M8, 0.30)),
        ("Boost(φ=0.4): 1+1D", make_probe_from_outer(build_boosted_outer(O8, 0.4, "axis_weight"), M8, 0.30)),
        ("Boost(φ=0.7): 1+1D", make_probe_from_outer(build_boosted_outer(O8, 0.7, "axis_weight"), M8, 0.30)),
        ("Global: 大域 O_8", make_probe_from_outer(O8, M8, 0.30)),
    ]

    # T0 = Tri(H) の基準背景行列
    T0_ref = tri_raw(H)
    Mb0, _ = extract_relation_matrices(T0_ref, O8)
    z0_sq = float(abs(Mb0[0, 0]) ** 2)
    norm_T0 = float(np.linalg.norm(T0_ref))

    eps_dyn = 0.04  # 動力学 τ=40 との比較用（弱場領域で ε^2 スケーリングを比較）

    log(f"  基準 ||Tri(H)|| = {norm_T0:.6e}, |M_bg^(0)[0,0]| = {abs(Mb0[0,0]):.6e}")
    log("  粒子モード               | T1(bg,pr)       | T2(bg,pr)       | δg_00^(2)[raw] | δg_00^(2)[norm] | Δln|bg0|(τ40)/ε² | 空間 7 軸 g_ij^(2) 固有値 [min .. max]")

    for name, P in probes:
        T0, T1, T2, T3, err_dec = decompose_tri_orders(H, P)
        Mb1, Mp1 = extract_relation_matrices(T1, O8)
        Mb2, Mp2 = extract_relation_matrices(T2, O8)

        n1_bg, n1_pr = float(np.linalg.norm(Mb1)), float(np.linalg.norm(Mp1))
        n2_bg, n2_pr = float(np.linalg.norm(Mb2)), float(np.linalg.norm(Mp2))

        # (a) 生の T2 による δg_00 = Re(conj(z0) * z2) / |z0|^2
        dg00_raw = float(np.real(np.conj(Mb0[0, 0]) * Mb2[0, 0]) / z0_sq)

        # (b) 全体ノルム規格化 ||T0 + ε T1 + ε^2 T2|| の 2 次補正を引いた正味の δg_00^(2)[norm]
        #     ||T0 + ε T1 + ε^2 T2||^2 = ||T0||^2 + ε^2 (||T1||^2 + 2 <T0, T2>) + ...
        #     → ln(|z_bg0| / ||T||) の ε^2 係数 = dg00_raw - (||T1||^2 + 2<T0, T2>) / (2 ||T0||^2)
        norm_corr = float((np.sum(T1 ** 2) + 2.0 * np.sum(T0 * T2)) / (2.0 * np.sum(T0 ** 2)))
        dg00_norm = dg00_raw - norm_corr

        # (c) 空間 7 軸の 2 次歪みテンソル（規格化補正込み）
        M0_im = Mb0[1:, 1:]
        M2_im = Mb2[1:, 1:]
        G_sp = np.real(M0_im.conj().T @ M2_im + M2_im.conj().T @ M0_im) / (2.0 * z0_sq) - norm_corr * np.eye(7)
        G_sp = 0.5 * (G_sp + G_sp.T)
        sp_eigs = np.linalg.eigvalsh(G_sp)

        # (d) 実際の τ=40 発展での Δln|M_bg[0,0]| / ε^2（弱場 ε=0.04）
        U = (H + eps_dyn * P)
        U = U / np.linalg.norm(U)
        for _ in range(40):
            U, _ = step_tri(U)
        Mb_40, _ = extract_relation_matrices(U, O8)
        dln_40_over_e2 = float(np.log(abs(Mb_40[0, 0]) / R0_bg0) / (eps_dyn ** 2))

        # 固有値の縮退構造を簡潔に表示
        uniq_eigs = np.round(sp_eigs, 4)
        eig_str = f"[{uniq_eigs[0]:+.3f}, {uniq_eigs[1]:+.3f}, ..., {uniq_eigs[-1]:+.3f}] (distinct={len(np.unique(np.round(sp_eigs, 3)))})"
        log(
            f"  {name:23s} | ({n1_bg:.1e},{n1_pr:.1e}) | ({n2_bg:.1e},{n2_pr:.1e}) | "
            f"{dg00_raw:+14.4f} | {dg00_norm:+15.4f} | {dln_40_over_e2:+16.4f} | {eig_str}"
        )

    # P4 (静止スカラー) と Boost(φ=0.4) の空間 7 軸固有値の全 7 本を詳細出力
    log("\n  [詳細] 代表 3 モードの空間 7 軸 g_ij^(2)[norm] 全 7 固有値 vs δg_00^(2)[norm]:")
    for idx_p in [0, 1, 4]:
        name, P = probes[idx_p]
        T0, T1, T2, T3, _ = decompose_tri_orders(H, P)
        Mb2, _ = extract_relation_matrices(T2, O8)
        norm_corr = float((np.sum(T1 ** 2) + 2.0 * np.sum(T0 * T2)) / (2.0 * np.sum(T0 ** 2)))
        dg00_norm = float(np.real(np.conj(Mb0[0, 0]) * Mb2[0, 0]) / z0_sq) - norm_corr
        M0_im = Mb0[1:, 1:]
        M2_im = Mb2[1:, 1:]
        G_sp = np.real(M0_im.conj().T @ M2_im + M2_im.conj().T @ M0_im) / (2.0 * z0_sq) - norm_corr * np.eye(7)
        sp_eigs = np.linalg.eigvalsh(0.5 * (G_sp + G_sp.T))
        e_str = ", ".join(f"{v:+.5f}" for v in sp_eigs)
        log(f"    {name:23s}: δg_00={dg00_norm:+.5f} | g_ij=[{e_str}]")

    # =========================================================================
    # [Part 2] 多殻 H_K = O_8^{⊗K} ⊗ M_8 (K=1, 2, 3) と摂動入り 64D の対数距離グラム行列
    # =========================================================================
    log("\n" + "-" * 120)
    log("[Part 2] 多殻 H_K = O_8^{⊗K} ⊗ M_8 (K=1, 2, 3) と粒子摂動入り 64D の対数距離グラム行列スペクトル")
    log("-" * 120)

    # まず K=1 で直接 64D テンソル H から抜いた W と直積構成の W が機械精度で一致するか検証
    idx_H, W_H_direct = extract_state_vertex_W(H)
    W_K1, W_O8_sq, W_M8_sq = build_multishell_state_W(O8, M8, K=1)
    # 全体正規化定数の比を合わせる
    scale_H = float(np.max(W_H_direct) / np.max(W_K1))
    diff_K1 = float(np.max(np.abs(W_H_direct - scale_H * W_K1)))
    log(f"  [検算] K=1 直接抽出 W_H vs 直積構成 W_K1 の最大誤差 = {diff_K1:.3e}")
    log(f"  [構造] O_8 の W_O8_sq 値域 = [{W_O8_sq.min():.6f}, {W_O8_sq.max():.6f}] (全頂点対で厳密定数=1.0)")
    log(f"  [構造] M_8 状態側 (2 頂点) の W_M8_sq = [[{W_M8_sq[0,0]:.6f}, {W_M8_sq[0,1]:.6f}], [{W_M8_sq[1,0]:.6f}, {W_M8_sq[1,1]:.6f}]]")

    log("\n  --- (2a) 多殻真空 H_K = O_8^{⊗K} ⊗ M_8（無摂動：K = 1, 2, 3）の対数距離 D_ij = -ln(W_ij / W_max) ---")
    log("   K | N_state | (pos, neg, zero) |  d_eff (PR) | top+3 / sum(+) | top+5 固有値 | min- 固有値")
    for K in [1, 2, 3]:
        W_K, _, _ = build_multishell_state_W(O8, M8, K)
        w_max = float(np.max(W_K))
        D_log = -np.log(np.maximum(W_K / w_max, 1e-300))
        np.fill_diagonal(D_log, 0.0)
        eigs = mds_gram_eigs(D_log)
        scale = max(float(np.max(np.abs(eigs))), 1e-30)
        pos = eigs[eigs > 1e-9 * scale]
        neg = eigs[eigs < -1e-9 * scale]
        zero = len(eigs) - len(pos) - len(neg)
        pr = participation_ratio(pos)
        top3_ratio = float(np.sum(pos[:3]) / max(np.sum(pos), 1e-30))
        top5_s = ", ".join(f"{v:.4f}" for v in pos[:5])
        neg_s = ", ".join(f"{v:.4f}" for v in neg[-3:]) if len(neg) > 0 else "none"
        log(f"  {K:2d} | {W_K.shape[0]:7d} | ({len(pos):4d},{len(neg):3d},{zero:4d}) | {pr:11.3f} |    {top3_ratio:10.5f} | [{top5_s}] | [{neg_s}]")

    log("\n  --- (2b) 粒子摂動入り 64D 状態 U = H + ε P（ε=0.06, τ=40 発展後）の対数距離グラム行列 ---")
    log("  粒子モード               | N_act | (pos, neg, zero) | d_eff(PR) | top+3/sum(+) | top+5 固有値 | min- 固有値")
    for name, P in [probes[0], probes[1], probes[2], probes[4], probes[6]]:
        U = H + 0.06 * P
        U = U / np.linalg.norm(U)
        for _ in range(40):
            U, _ = step_tri(U)
        _, W_U = extract_state_vertex_W(U)
        w_max = float(np.max(W_U))
        D_log = -np.log(np.maximum(W_U / w_max, 1e-300))
        np.fill_diagonal(D_log, 0.0)
        eigs = mds_gram_eigs(D_log)
        scale = max(float(np.max(np.abs(eigs))), 1e-30)
        pos = eigs[eigs > 1e-9 * scale]
        neg = eigs[eigs < -1e-9 * scale]
        zero = len(eigs) - len(pos) - len(neg)
        pr = participation_ratio(pos)
        top3_ratio = float(np.sum(pos[:3]) / max(np.sum(pos), 1e-30))
        top5_s = ", ".join(f"{v:.4f}" for v in pos[:5])
        neg_s = ", ".join(f"{v:.4f}" for v in neg[-3:]) if len(neg) > 0 else "none"
        log(f"  {name:23s} | {W_U.shape[0]:5d} | ({len(pos):3d},{len(neg):3d},{zero:3d}) | {pr:9.3f} |   {top3_ratio:10.5f} | [{top5_s}] | [{neg_s}]")

    log(f"\nElapsed: {time.time() - t0:.2f} s")
    out_path = "results/tri_loop_D3_hp2_gravity_and_multishell_gram_v0.txt"
    with open(out_path, "w", encoding="utf-8") as f:
        f.write("\n".join(lines) + "\n")
    log(f"Saved log to {out_path}")


if __name__ == "__main__":
    run()
