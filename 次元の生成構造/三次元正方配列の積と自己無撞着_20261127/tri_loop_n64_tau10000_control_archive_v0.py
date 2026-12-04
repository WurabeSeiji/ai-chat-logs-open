#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
対照台帳 ①：無改変フル 64×64×64 長期走行（前段 200 歩＋Case 1 / Case 2 τ=0..10000）の
厳密 0-diff 再現および相転移前後・初期値・固定点状態保存スクリプト v0。

厳守事項：
- 元の tri_loop_n64_tau10000_sweep_v0.py / tri_loop_n64_tau10000_sweep_save_v0.py の計算本体
  （演算順序・配列形状・BLAS 呼出・乱数ゼロ）を 1 文字も変更しない。
- 唯一の変更は、指定ステップで U.copy() を辞書へ退避して新規 .npz へ保存する機能、
  および実行直後に既存一次ログ (results/tri_loop_n64_tau10000_case{1,2}.txt) と
  所要時間行を除く全行が完全一致（0-diff）することを自動検証する機能のみ。
- 既存ログ・既存 .npz は一切上書きしない。

使い方:
  /usr/bin/python3 tri_loop_n64_tau10000_control_archive_v0.py --case 2 --save-pre
  /usr/bin/python3 tri_loop_n64_tau10000_control_archive_v0.py --case 1
"""
import argparse
import os
import sys
import time
import numpy as np
from bm_product_algebra_tables_v0 import make_mult_table
from tri_loop_large_crystal_v0 import tri_prod_fast, tensor_prod_3d, proj_dist

PRE_SAVE_STEPS = {0, 36, 45, 55, 65, 69, 70, 200}

CASE1_SAVE_TAUS = {
    0, 18,
    19, 22, 24, 25, 26, 40,
    49, 50, 51, 52, 53,
    100, 500, 800,
    884, 900, 910, 915, 917, 919, 925, 926, 927, 928, 950,
    1000, 5000, 10000,
}

CASE2_SAVE_TAUS = {
    0, 50, 85, 88,
    89, 90, 91, 92, 93, 95, 100, 105, 110,
    113, 115, 118, 120, 121, 122, 123, 124, 125,
    200, 500, 1000, 3000, 5000,
    5500, 6000, 6283, 6300, 6400, 6501, 6511, 6521, 6531, 6535, 6538, 6540, 6541, 6545, 6550,
    7000, 10000,
}


def step_tri(U):
    P = tri_prod_fast(U)
    nrm = float(np.linalg.norm(P))
    if nrm < 1e-15:
        return np.zeros_like(U), 0.0
    return P / nrm, nrm


def svd_top(U, k=6):
    U6 = U.reshape(8, 8, 8, 8, 8, 8).transpose(0, 2, 4, 1, 3, 5).reshape(512, 512)
    sv = np.linalg.svd(U6, compute_uv=False)
    return sv[:k], int(np.sum(sv > 1e-4))


def verify_zero_diff(ref_path, lines):
    if not os.path.exists(ref_path):
        print(f"[FAIL] 参照ログが存在しません（対照検証不可）: {ref_path}", flush=True)
        return False
    with open(ref_path, "r", encoding="utf-8") as f:
        ref_lines = [ln.rstrip("\r\n") for ln in f.readlines()]
    new_lines = [ln.rstrip("\r\n") for ln in "\n".join(lines).splitlines()]

    ref_cmp = [ln for ln in ref_lines if not ln.strip().startswith("総所要時間:")]
    new_cmp = [ln for ln in new_lines if not ln.strip().startswith("総所要時間:")]

    if ref_cmp == new_cmp:
        print(f"[PASS] ログ 0-diff 完全一致を確認: {ref_path} (比較行数={len(ref_cmp)})", flush=True)
        return True

    print(f"[FAIL] 参照ログと不一致を検出: {ref_path} (ref={len(ref_cmp)}行, new={len(new_cmp)}行)", flush=True)
    for idx, (a, b) in enumerate(zip(ref_cmp, new_cmp)):
        if a != b:
            print(f"  最初の不一致 行 {idx + 1}:", flush=True)
            print(f"    REF: {a}", flush=True)
            print(f"    NEW: {b}", flush=True)
            break
    return False


def verify_exact_npz(ref_npz_path, saved_states):
    if not os.path.exists(ref_npz_path):
        print(f"[FAIL] 参照 .npz が存在しません（配列ビット一致検証不可）: {ref_npz_path}", flush=True)
        return False
    ref_data = np.load(ref_npz_path)
    keys = list(ref_data.files)
    for k in keys:
        if k not in saved_states:
            print(f"[FAIL] 参照 .npz のキー {k} が新規保存対象に含まれていません", flush=True)
            return False
        a = ref_data[k]
        b = saved_states[k]
        if not np.array_equal(a, b):
            max_diff = float(np.max(np.abs(a - b)))
            print(f"[FAIL] 配列ビット不一致: {k} (max_abs_diff={max_diff:.3e})", flush=True)
            return False
    print(f"[PASS] 配列ビット完全一致 (np.array_equal, max_diff=0.0): {ref_npz_path} ({len(keys)} 時点)", flush=True)
    return True


def run_sweep(case_id, max_tau, save_pre):
    t0 = time.time()
    os.makedirs("results", exist_ok=True)
    lines = []

    def log(s=""):
        print(s, flush=True)
        lines.append(s)

    O8 = np.array(make_mult_table(8), dtype=np.float64)
    T0 = tensor_prod_3d(O8, O8)
    U = T0.copy()
    U[0, 1, 0] += 1e-4
    U /= np.linalg.norm(U)

    pre_states = {}
    if save_pre and 0 in PRE_SAVE_STEPS:
        pre_states["U_pre0"] = U.copy()

    for pre_step in range(1, 201):
        U, _ = step_tri(U)
        if save_pre and pre_step in PRE_SAVE_STEPS:
            pre_states[f"U_pre{pre_step}"] = U.copy()

    H6 = U.reshape(8, 8, 8, 8, 8, 8).transpose(0, 2, 4, 1, 3, 5).reshape(512, 512)
    Uu, _, Vtv = np.linalg.svd(H6, full_matrices=False)
    outer = Uu[:, 0].reshape(8, 8, 8)
    inner = Vtv[0, :].reshape(8, 8, 8)

    if case_id == 1:
        label = "Case 1 (外側 O8 実数種 (0,1,0)+1e-4)"
        out_r = outer.copy()
        out_r[0, 1, 0] += 1e-4
        U = tensor_prod_3d(out_r, inner)
        save_taus = CASE1_SAVE_TAUS
    elif case_id == 2:
        label = "Case 2 (大域丸め誤差種 ~1e-16, SVD再構成)"
        U = tensor_prod_3d(outer, inner)
        save_taus = CASE2_SAVE_TAUS
    else:
        raise ValueError("case_id must be 1 or 2")

    U /= np.linalg.norm(U)

    log("=" * 80)
    log(f"[{label}] フル 64×64×64 厳密スイープ: τ = 0 -> {max_tau}")
    log("=" * 80)

    checkpoints = {
        0, 50, 100, 200, 500, 800, 900, 950, 1000,
        1500, 2000, 2500, 3000, 4000, 5000,
        6000, 7000, 8000, 9000, 10000
    }
    saved_states = {}

    prev_nrm = None
    last_jump_log = -999
    jump_count = 0

    for tau in range(0, max_tau + 1):
        if tau == 0:
            P0 = tri_prod_fast(U)
            nrm = float(np.linalg.norm(P0))
            d1 = 0.0
        else:
            U_next, nrm = step_tri(U)
            if nrm == 0.0:
                log(f"  τ={tau:5d}: ゼロ消滅")
                break
            d1 = proj_dist(U, U_next)
            U = U_next

        if tau in save_taus:
            saved_states[f"U_tau{tau}"] = U.copy()

        is_cp = (tau in checkpoints)
        is_jump = (prev_nrm is not None and abs(nrm - prev_nrm) > 2e-3)

        if is_cp or (is_jump and (jump_count < 60 or tau - last_jump_log >= 10)):
            absU = np.abs(U)
            mask = absU > 1e-5
            nz = int(np.sum(mask))
            di = int(np.sum(np.any(mask, axis=(1, 2))))
            dj = int(np.sum(np.any(mask, axis=(0, 2))))
            dk = int(np.sum(np.any(mask, axis=(0, 1))))
            ipr = float(np.sum(absU ** 4))
            n_eff = (1.0 / ipr) if ipr > 0 else 0.0
            sv, rnk = svd_top(U, 6)
            sv_str = ",".join(f"{v:.4f}" for v in sv[:4])
            tag = " [★急変]" if is_jump else ""
            if is_jump:
                jump_count += 1
                last_jump_log = tau
            log(f"  τ={tau:5d}: nz={nz:5d}, N_eff={n_eff:7.2f}, 軸=({di:2d},{dj:2d},{dk:2d}), "
                f"||P||={nrm:.6f}, d1={d1:.3f}, sv=({sv_str}; r={rnk}){tag}")

        prev_nrm = nrm

    U6 = U.reshape(8, 8, 8, 8, 8, 8).transpose(0, 2, 4, 1, 3, 5).reshape(512, 512)
    Uu, Sv, Vtv = np.linalg.svd(U6, full_matrices=False)
    out1 = Uu[:, 0].reshape(8, 8, 8)
    in1 = Vtv[0, :].reshape(8, 8, 8)
    eo_avg = (np.sum(out1 ** 2, axis=(1, 2)) + np.sum(out1 ** 2, axis=(0, 2)) + np.sum(out1 ** 2, axis=(0, 1))) / 3.0
    ei_avg = (np.sum(in1 ** 2, axis=(1, 2)) + np.sum(in1 ** 2, axis=(0, 2)) + np.sum(in1 ** 2, axis=(0, 1))) / 3.0
    U_abs2 = np.abs(U) ** 2
    U_abs2_6 = U_abs2.reshape(8, 8, 8, 8, 8, 8)
    eA_i = np.sum(U_abs2_6, axis=(1, 2, 3, 4, 5))
    eA_j = np.sum(U_abs2_6, axis=(0, 1, 3, 4, 5))
    eA_k = np.sum(U_abs2_6, axis=(0, 1, 2, 3, 5))
    eA_tot = (eA_i + eA_j + eA_k) / 3.0

    log("\n" + "-" * 80)
    log(f"[最終状態 τ={max_tau} 解剖]")
    log(f"  SVD 上位 8 特異値: {np.round(Sv[:8], 6).tolist()}")
    log(f"  全体エネルギーの外側 8 軸 (A=0..7) 分布: {np.round(eA_tot, 5).tolist()}")
    log(f"  第1特異ベクトル外側 8 軸分布:            {np.round(eo_avg, 5).tolist()}")
    log(f"  第1特異ベクトル内側 8 軸分布:            {np.round(ei_avg, 5).tolist()}")
    log(f"  総所要時間: {time.time() - t0:.2f} 秒")

    out_path = os.path.join("results", f"tri_loop_n64_tau{max_tau}_case{case_id}_control_archive_check.txt")
    with open(out_path, "w", encoding="utf-8") as f:
        f.write("\n".join(lines) + "\n")
    print(f"  ログ保存先: {out_path}", flush=True)

    ref_path = os.path.join("results", f"tri_loop_n64_tau{max_tau}_case{case_id}.txt")
    ok = verify_zero_diff(ref_path, lines)
    if ok and case_id == 2 and max_tau == 10000:
        ref_npz = os.path.join("results", "tri_loop_n64_tau10000_case2_exact_states.npz")
        ok = verify_exact_npz(ref_npz, saved_states)

    if not ok:
        print("[ABORT] 0-diff 検証不合格のため .npz は保存しません。", flush=True)
        sys.exit(1)

    if save_pre:
        pre_npz = os.path.join("results", "tri_loop_n64_tau10000_pre200_exact_states.npz")
        np.savez_compressed(pre_npz, **pre_states)
        print(f"  前段保存先: {pre_npz} ({len(pre_states)} 時点)", flush=True)

    npz_path = os.path.join("results", f"tri_loop_n64_tau{max_tau}_case{case_id}_control_states.npz")
    np.savez_compressed(npz_path, **saved_states)
    print(f"  状態保存先: {npz_path} ({len(saved_states)} 時点)", flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--case", type=int, required=True, choices=[1, 2])
    p.add_argument("--max-tau", type=int, default=10000)
    p.add_argument("--save-pre", action="store_true", help="前段 200 歩 (pre_0..pre_200) の状態も保存する")
    args = p.parse_args()
    run_sweep(args.case, args.max_tau, args.save_pre)
