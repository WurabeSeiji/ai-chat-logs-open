#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
本丸 D・N = 512 (O_8 ⊗ O_8 ⊗ M_8) 解凍・多段相転移 長時間走行プログラム v0
（再現性確保のため実行前に保存・乱数ゼロ・Tri 無改変・近似打ち切りゼロ）

構成：
  [Stage 0] 圧縮厳密エンジン (I × J × I 閉包) の機械精度検算 (< 1e-14) および
            対照実験：第 2 速報 Case 2 (N=64, τ=0..10,000) の厳密再現と初期値保存
            -> results/init_n64_case2_layer3_layer4.npz
  [Stage 1] 対照実験：N=512 Case 1 型（外側 O_8 ⊗ O_8 に局所実数種 (0,1,0)+1e-4）
            短時間走行 (τ=0..300) による「一瞬で壊れるか・復元力が耐えるか」の切り分け
            -> results/init_n512_case1_local_seed.npz
  [Stage 2] 本命長時間走行：N=512 Case 2 型（SVD 再構成による大域極微小種 ~1e-16）
            長期走行 (τ=0..5,000) と相転移ごとの初期値チェックポイント自動保存
            -> results/init_n512_case2_thaw_tauXXXX.npz

数学的厳密性（圧縮閉包定理）：
  H_512 = O_8 ⊗ O_8 ⊗ M_8 の活性添字は、
    軸 i, k: I = {8*m + a | m=0..63, a ∈ {4,5}} (サイズ n_I = 128)
    軸 j   : J = {8*m + b | m=0..63, b ∈ {0,1}} (サイズ n_J = 128)
  であり、T が I × J × I 上のみ非ゼロのとき、Tri(T)_{ijk} = Σ_{p,q,r} T_{ipq} T_{qjr} T_{rpk}
  は厳密に I × J × I の内部に閉じる（外側は数学的恒等式として厳密 0）。
  したがって (128, 128, 128) 配列上の BLAS 2 回計算は、フル 512^3 配列の厳密計算と
  近似・打ち切りゼロで完全同値である。
"""
import argparse
import os
import sys
import time
import numpy as np
from bm_product_algebra_tables_v0 import make_mult_table
from tri_loop_large_crystal_v0 import tri_prod_fast, tensor_prod_3d, proj_dist


def tri_prod_compressed(T_sub):
    """
    I × J × I (shape = (nI, nJ, nI)) 上の厳密三角形ループ積。
      R[i, j, k] = sum_{p∈J, q∈I, r∈I} T[i, p, q] * T[q, j, r] * T[r, p, k]
      Step 1: X[i, p, j, r] = sum_q T[i, p, q] * T[q, j, r]
      Step 2: R[i, j, k]    = sum_{r, p} X[i, j, r, p] * T[r, p, k]
    """
    nI, nJ, nI2 = T_sub.shape
    assert nI == nI2
    X = (T_sub.reshape(nI * nJ, nI) @ T_sub.reshape(nI, nJ * nI)).reshape(nI, nJ, nJ, nI)
    X_ijrp = np.ascontiguousarray(X.transpose(0, 2, 3, 1)).reshape(nI * nJ, nI * nJ)
    R = (X_ijrp @ T_sub.reshape(nI * nJ, nI)).reshape(nI, nJ, nI)
    return R


def step_tri_compressed(U):
    P = tri_prod_compressed(U)
    nrm = float(np.linalg.norm(P))
    if nrm < 1e-30:
        return np.zeros_like(U), 0.0
    return P / nrm, nrm


def build_M8_from_rapid1(O8):
    """第 1・第 2 速報と完全に同一手順で N=64 step 200 の H = O_8 ⊗ M_8 から outer, inner (M_8) を抽出"""
    T0 = tensor_prod_3d(O8, O8)
    U = T0.copy()
    U[0, 1, 0] += 1e-4
    U /= np.linalg.norm(U)
    for _ in range(200):
        P = tri_prod_fast(U)
        U = P / float(np.linalg.norm(P))
    H6 = U.reshape(8, 8, 8, 8, 8, 8).transpose(0, 2, 4, 1, 3, 5).reshape(512, 512)
    Uu, _, Vtv = np.linalg.svd(H6, full_matrices=False)
    outer8 = Uu[:, 0].reshape(8, 8, 8)
    inner8 = Vtv[0, :].reshape(8, 8, 8)
    # 活性添字 (4,5) x (0,1) x (4,5) の 2x2x2 コアを抽出
    M8_sub = inner8[np.ix_([4, 5], [0, 1], [4, 5])].copy()
    return U, outer8, inner8, M8_sub


def tensor_prod_ij(A_out, M_sub):
    """
    A_out (m, m, m) と M_sub (2, 2, 2) のクロネッカー積 -> (2m, 2m, 2m)
    """
    m = A_out.shape[0]
    C = np.einsum("ijk,abc->iajbkc", A_out, M_sub).reshape(2 * m, 2 * m, 2 * m)
    return C


def svd_rank_outer_inner(U_sub, n_out):
    """
    圧縮テンソル U_sub (2*n_out, 2*n_out, 2*n_out) の外側 (n_out^3) × 内側 (2^3=8)
    SVD 特異値上位 8 個と rank (>1e-4) を返す。
    """
    M = U_sub.reshape(n_out, 2, n_out, 2, n_out, 2).transpose(0, 2, 4, 1, 3, 5).reshape(n_out ** 3, 8)
    sv = np.linalg.svd(M, compute_uv=False)
    return sv, int(np.sum(sv > 1e-4))


def outer_shell_energies(U_sub, n_out):
    """外側第 1 殻 (8 軸) のエネルギー分布（N=64 なら A=0..7、N=512 なら最外殻 A1=0..7）"""
    a2 = np.abs(U_sub) ** 2
    s = n_out // 8
    # (8, s, 2, 8, s, 2, 8, s, 2)
    a2_9 = a2.reshape(8, s, 2, 8, s, 2, 8, s, 2)
    e_i = np.sum(a2_9, axis=(1, 2, 3, 4, 5, 6, 7, 8))
    e_j = np.sum(a2_9, axis=(0, 1, 2, 4, 5, 6, 7, 8))
    e_k = np.sum(a2_9, axis=(0, 1, 2, 3, 4, 5, 7, 8))
    return (e_i + e_j + e_k) / 3.0


def diag_metrics(U_sub, n_out, nrm, d1, compute_svd=True):
    absU = np.abs(U_sub)
    mask = absU > 1e-5
    nz = int(np.sum(mask))
    tot_full = (n_out * 8) ** 3
    fill_pct = 100.0 * nz / tot_full
    di = int(np.sum(np.any(mask, axis=(1, 2))))
    dj = int(np.sum(np.any(mask, axis=(0, 2))))
    dk = int(np.sum(np.any(mask, axis=(0, 1))))
    ipr = float(np.sum(absU ** 4))
    n_eff = (1.0 / ipr) if ipr > 0 else 0.0
    if compute_svd:
        sv, rnk = svd_rank_outer_inner(U_sub, n_out)
    else:
        sv, rnk = np.zeros(8), -1
    return {
        "nz": nz,
        "fill_pct": fill_pct,
        "di": di,
        "dj": dj,
        "dk": dk,
        "n_eff": n_eff,
        "nrm": nrm,
        "d1": d1,
        "sv": sv,
        "rnk": rnk,
    }


def save_checkpoint(path, U_sub, meta):
    np.savez_compressed(path, U_sub=U_sub, **meta)


def run():
    parser = argparse.ArgumentParser()
    parser.add_argument("--max-tau-512", type=int, default=5000)
    parser.add_argument("--case1-steps", type=int, default=300)
    args = parser.parse_args()

    t_start = time.time()
    os.makedirs("results", exist_ok=True)
    log_path = "results/tri_loop_n512_thaw_long_run_v0.log"
    log_f = open(log_path, "w", encoding="utf-8", buffering=1)

    def log(s=""):
        ts = time.strftime("%H:%M:%S")
        line = f"[{ts}] {s}" if s else ""
        print(line, flush=True)
        log_f.write(line + "\n")
        log_f.flush()

    log("=" * 116)
    log("本丸 D・N = 512 (O_8 ⊗ O_8 ⊗ M_8) 解凍・多段相転移 長時間走行 v0")
    log("乱数ゼロ・Tri 無改変・近似打ち切りゼロ・圧縮厳密エンジン (128×128×128)")
    log("=" * 116)

    O8 = np.array(make_mult_table(8), dtype=np.float64)
    H64_full, outer8, inner8, M8_sub = build_M8_from_rapid1(O8)

    # =========================================================================
    # [Stage 0] 圧縮厳密エンジンの機械精度検算 & 第 2 速報 Case 2 (N=64) 対照再現
    # =========================================================================
    log("\n" + "-" * 116)
    log("[Stage 0] 圧縮厳密エンジンの機械精度検算 (N=64) および第 2 速報 Case 2 (τ=0..10,000) 対照再現・保存")
    log("-" * 116)

    # N=64 の Case 2 初期値: tensor_prod_3d(outer8, inner8)
    U64_full = tensor_prod_3d(outer8, inner8)
    U64_full /= np.linalg.norm(U64_full)
    I64 = [8 * m + a for m in range(8) for a in (4, 5)]
    J64 = [8 * m + b for m in range(8) for b in (0, 1)]
    U64_sub = U64_full[np.ix_(I64, J64, I64)].copy()

    # 1 ステップ検算（フル 64^3 vs 圧縮 16^3）
    P_full = tri_prod_fast(U64_full)
    P_sub = tri_prod_compressed(U64_sub)
    err_in = float(np.max(np.abs(P_full[np.ix_(I64, J64, I64)] - P_sub)))
    P_full_zero = P_full.copy()
    P_full_zero[np.ix_(I64, J64, I64)] = 0.0
    err_out = float(np.max(np.abs(P_full_zero)))
    log(f"  [検算] 圧縮エンジン誤差: 内部 max_diff = {err_in:.3e}, 外部漏れ max = {err_out:.3e}")
    assert err_in < 1e-14 and err_out < 1e-14, f"Compression check failed: {err_in}, {err_out}"

    # N=64 Case 2 を τ=0..10,000 まで再現実行し、第 3 層 (τ=1000) と第 4 層 (τ=10000) を保存
    t0_s0 = time.time()
    U = U64_sub.copy()
    U_n64_l3 = None
    U_n64_l4 = None
    cp64 = {0, 100, 124, 1000, 5000, 6541, 10000}
    for tau in range(10001):
        if tau == 0:
            nrm = float(np.linalg.norm(tri_prod_compressed(U)))
            d1 = 0.0
        else:
            U_next, nrm = step_tri_compressed(U)
            d1 = proj_dist(U, U_next)
            U = U_next
        if tau in cp64:
            m = diag_metrics(U, 8, nrm, d1, compute_svd=True)
            sv_s = ",".join(f"{v:.4f}" for v in m["sv"][:4])
            log(f"  [N64-Case2] τ={tau:5d}: nz={m['nz']:5d} ({m['fill_pct']:.3f}%), N_eff={m['n_eff']:6.2f}, "
                f"軸=({m['di']:2d},{m['dj']:2d},{m['dk']:2d}), ||P||={nrm:.6f}, d1={d1:.3f}, sv=({sv_s}; r={m['rnk']})")
        if tau == 1000:
            U_n64_l3 = U.copy()
        if tau == 10000:
            U_n64_l4 = U.copy()

    eA_64 = outer_shell_energies(U_n64_l4, 8)
    log(f"  [N64-Case2] τ=10000 外側 8 軸エネルギー分布: {np.round(eA_64, 5).tolist()} (所要 {time.time()-t0_s0:.2f}s)")
    np.savez_compressed(
        "results/init_n64_case2_layer3_layer4.npz",
        U_layer3_tau1000=U_n64_l3,
        U_layer4_tau10000=U_n64_l4,
        I_idx=np.array(I64),
        J_idx=np.array(J64),
    )
    log("  [保存] results/init_n64_case2_layer3_layer4.npz")

    # =========================================================================
    # [Stage 1] 対照実験：N = 512 Case 1 型（外側 O_8 ⊗ O_8 に局所実数種 (0,1,0)+1e-4）
    # =========================================================================
    log("\n" + "-" * 116)
    log(f"[Stage 1] 対照実験：N = 512 Case 1 型（外側 O_8 ⊗ O_8 に局所実数種 (0,1,0)+1e-4, τ=0..{args.case1_steps}）")
    log("  目的：N=64 と同様に一瞬で低ランク崩壊するか、N=512 の復元力が耐えるかを切り分ける")
    log("-" * 116)

    O8_2 = tensor_prod_3d(O8, O8)
    O8_2_c1 = O8_2.copy()
    O8_2_c1[0, 1, 0] += 1e-4
    U512_c1 = tensor_prod_ij(O8_2_c1, M8_sub)
    U512_c1 /= float(np.linalg.norm(U512_c1))

    I512 = [8 * m + a for m in range(64) for a in (4, 5)]
    J512 = [8 * m + b for m in range(64) for b in (0, 1)]

    t0_s1 = time.time()
    U = U512_c1.copy()
    cp_c1 = {0, 1, 5, 10, 20, 25, 30, 40, 50, 75, 100, 150, 200, 300}
    prev_nrm = None
    c1_snaps = {}
    for tau in range(args.case1_steps + 1):
        if tau == 0:
            nrm = float(np.linalg.norm(tri_prod_compressed(U)))
            d1 = 0.0
        else:
            U_next, nrm = step_tri_compressed(U)
            if nrm == 0.0:
                log(f"  [N512-Case1] τ={tau:4d}: ゼロ消滅")
                break
            d1 = proj_dist(U, U_next)
            U = U_next
        is_jump = (prev_nrm is not None and abs(nrm - prev_nrm) > 5e-4)
        if tau in cp_c1 or (is_jump and tau <= 120):
            m = diag_metrics(U, 64, nrm, d1, compute_svd=True)
            sv_s = ",".join(f"{v:.4f}" for v in m["sv"][:4])
            tag = " [★急変]" if is_jump else ""
            log(f"  [N512-Case1] τ={tau:4d}: nz={m['nz']:7d} ({m['fill_pct']:.4f}%), N_eff={m['n_eff']:8.2f}, "
                f"軸=({m['di']:3d},{m['dj']:3d},{m['dk']:3d}), ||P||={nrm:.6f}, d1={d1:.3f}, sv=({sv_s}; r={m['rnk']}){tag}")
        if tau in (0, 50, 100, 300):
            c1_snaps[f"U_tau{tau}"] = U.copy()
        prev_nrm = nrm

    log(f"  [N512-Case1] 完了 (所要 {time.time()-t0_s1:.2f}s)")
    save_checkpoint(
        "results/init_n512_case1_local_seed.npz",
        U,
        {"I_idx": np.array(I512), "J_idx": np.array(J512), **c1_snaps},
    )
    log("  [保存] results/init_n512_case1_local_seed.npz")

    # =========================================================================
    # [Stage 2] 本命長時間走行：N = 512 Case 2 型（SVD 再構成による大域極微小種 ~1e-16）
    # =========================================================================
    log("\n" + "-" * 116)
    log(f"[Stage 2] 本命長時間走行：N = 512 Case 2 型（SVD 再構成による大域極微小種 ~1e-16, τ=0..{args.max_tau_512}）")
    log("  構成：H_512 = O_8 ⊗ O_8 ⊗ M_8 を (128, 128×128) 行列として SVD 再構成（乱数ゼロ、全 3 殻に ~1e-16 の大域種）")
    log("-" * 116)

    H512_exact = tensor_prod_ij(O8_2, M8_sub)
    H512_exact /= float(np.linalg.norm(H512_exact))

    # Case 2 型の SVD 再構成（乱数ゼロで全 3 殻に ~1e-16 の確定的大域丸め誤差種を自然付与）
    # さらに、もし (128, 16384) の SVD だけだと対称性が残りすぎる場合に備え、
    # 外側 64^3 の (64, 4096) SVD 再構成 × 内側 M8_sub の再構成を行う
    M_o64 = O8_2.reshape(64, 4096)
    u_o, s_o, vt_o = np.linalg.svd(M_o64, full_matrices=False)
    O8_2_svd = (u_o * s_o) @ vt_o
    O8_2_svd = O8_2_svd.reshape(64, 64, 64)
    seed_diff_o = float(np.max(np.abs(O8_2_svd - O8_2)))

    U512_c2 = tensor_prod_ij(O8_2_svd, M8_sub)
    # 全 3 殻エンタングルも許容するため、(128, 16384) でも 1 回 SVD 再構成を通す
    u_f, s_f, vt_f = np.linalg.svd(U512_c2.reshape(128, 128 * 128), full_matrices=False)
    U512_c2 = ((u_f * s_f) @ vt_f).reshape(128, 128, 128)
    U512_c2 /= float(np.linalg.norm(U512_c2))
    seed_diff_tot = float(np.max(np.abs(U512_c2 - H512_exact)))
    log(f"  [種確認] 外側 SVD 丸め誤差 max = {seed_diff_o:.3e}, 全体 SVD 丸め誤差 max = {seed_diff_tot:.3e}")

    t0_s2 = time.time()
    U = U512_c2.copy()
    prev_nrm = None
    prev_rnk = 1
    last_jump_log = -999
    jump_count = 0
    static_streak = 0

    save_taus = {0, 100, 200, 500, 1000, 2000, 3000, 5000}
    log_taus = {0, 10, 20, 50, 75, 100, 150, 200, 300, 400, 500, 750, 1000, 1500, 2000, 2500, 3000, 3500, 4000, 4500, 5000}

    for tau in range(args.max_tau_512 + 1):
        step_t0 = time.time()
        if tau == 0:
            nrm = float(np.linalg.norm(tri_prod_compressed(U)))
            d1 = 0.0
        else:
            U_next, nrm = step_tri_compressed(U)
            if nrm == 0.0:
                log(f"  [N512-Case2] τ={tau:5d}: ゼロ消滅")
                break
            d1 = proj_dist(U, U_next)
            U = U_next

        is_jump = (prev_nrm is not None and abs(nrm - prev_nrm) > 5e-4)
        is_log = (tau in log_taus) or (tau % 250 == 0) or (is_jump and (jump_count < 80 or tau - last_jump_log >= 10))

        if is_log:
            m = diag_metrics(U, 64, nrm, d1, compute_svd=True)
            sv_s = ",".join(f"{v:.4f}" for v in m["sv"][:4])
            elapsed = time.time() - t0_s2
            sps = elapsed / max(tau, 1)
            tag = " [★急変]" if is_jump else ""
            if is_jump:
                jump_count += 1
                last_jump_log = tau
            log(f"  [N512-Case2] τ={tau:5d}: nz={m['nz']:7d} ({m['fill_pct']:.4f}%), N_eff={m['n_eff']:8.2f}, "
                f"軸=({m['di']:3d},{m['dj']:3d},{m['dk']:3d}), ||P||={nrm:.6f}, d1={d1:.3f}, "
                f"sv=({sv_s}; r={m['rnk']}) [{elapsed:.1f}s, {sps:.3f}s/step]{tag}")

            # ランク跳躍を検知したら自動チェックポイント保存
            if m["rnk"] != prev_rnk and tau > 0:
                cp_path = f"results/init_n512_case2_rank{m['rnk']}_tau{tau}.npz"
                save_checkpoint(cp_path, U, {"tau": tau, "nrm": nrm, "d1": d1, "I_idx": np.array(I512), "J_idx": np.array(J512)})
                log(f"    -> [相転移チェックポイント自動保存] {cp_path}")
                prev_rnk = m["rnk"]

        if tau in save_taus:
            cp_path = f"results/init_n512_case2_thaw_tau{tau}.npz"
            save_checkpoint(cp_path, U, {"tau": tau, "nrm": nrm, "d1": d1, "I_idx": np.array(I512), "J_idx": np.array(J512)})
            log(f"    -> [定期チェックポイント保存] {cp_path}")

        if tau > 50 and d1 < 1e-8:
            static_streak += 1
            if static_streak == 20:
                log(f"  [N512-Case2] τ={tau:5d}: 完全静止固定点 (d1 < 1e-8 が 20 歩連続) 到達のため早期終了")
                cp_path = f"results/init_n512_case2_final_tau{tau}.npz"
                save_checkpoint(cp_path, U, {"tau": tau, "nrm": nrm, "d1": d1, "I_idx": np.array(I512), "J_idx": np.array(J512)})
                log(f"    -> [最終固定点保存] {cp_path}")
                break
        else:
            static_streak = 0

        prev_nrm = nrm

    # 最終状態の構造解剖
    eA_512 = outer_shell_energies(U, 64)
    m_fin = diag_metrics(U, 64, prev_nrm if prev_nrm is not None else 0.0, d1, compute_svd=True)
    log("\n" + "-" * 116)
    log(f"[Stage 2 最終状態解剖 (τ={tau})]")
    log(f"  nz = {m_fin['nz']} ({m_fin['fill_pct']:.4f}%), N_eff = {m_fin['n_eff']:.2f}, 軸 = ({m_fin['di']},{m_fin['dj']},{m_fin['dk']})")
    log(f"  SVD 上位 8 特異値: {np.round(m_fin['sv'][:8], 6).tolist()}")
    log(f"  最外殻 8 軸エネルギー分布: {np.round(eA_512, 5).tolist()}")
    log(f"  総所要時間: {time.time() - t_start:.2f} 秒")
    log("=" * 116)
    log_f.close()


if __name__ == "__main__":
    run()
