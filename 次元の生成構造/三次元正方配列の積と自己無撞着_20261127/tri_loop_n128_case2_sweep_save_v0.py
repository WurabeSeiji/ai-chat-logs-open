#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
N = 128 (O_8 ⊗ H_4 ⊗ H_4) Case 2 厳密スイープ・状態保存スクリプト v0：
N = 64 (tri_loop_n64_tau10000_sweep_save_v0.py) とサイズ以外を 100% 同一条件とし、
高速化・圧縮・近似・乱数を一切使わず、無改変フル 128×128×128 の tri_prod_fast で
results/tri_loop_n128_case2_init_exact.npz の U_case2_tau0 から厳密追跡・状態保存する。

特徴：
- チェックポイントおよび急変点（|Δ||P||| > 2e-3）を逐次ログ出力
- 重要スナップショット（tau=0, 10, 50, 100, 200, 500, 1000 等および最終点・静止到達点）を .npz に保存
- 完全静止固定点（d1 < 1e-12 が 50 ステップ連続）に到達した場合は静止到達時刻を記録して終了可能
"""

import argparse
import os
import time
import numpy as np

from tri_loop_large_crystal_v0 import tri_prod_fast, proj_dist


INIT_NPZ = "results/tri_loop_n128_case2_init_exact.npz"
OUT_NPZ = "results/tri_loop_n128_case2_exact_states.npz"
OUT_TXT = "results/tri_loop_n128_case2_sweep_v0.txt"


def step_tri(U):
    P = tri_prod_fast(U)
    nrm = float(np.linalg.norm(P))
    if nrm < 1e-15:
        return np.zeros_like(U), 0.0
    return P / nrm, nrm


def svd_top_128(U, k=6):
    U6 = U.reshape(8, 16, 8, 16, 8, 16).transpose(0, 2, 4, 1, 3, 5).reshape(512, 4096)
    sv = np.linalg.svd(U6, compute_uv=False)
    return sv[:k], int(np.sum(sv > 1e-4))


def run_sweep(max_tau, stop_on_static=True):
    t0 = time.time()
    os.makedirs("results", exist_ok=True)
    lines = []

    def log(s=""):
        print(s, flush=True)
        lines.append(s)

    if not os.path.exists(INIT_NPZ):
        raise FileNotFoundError(f"初期データが見つかりません: {INIT_NPZ}")

    init_data = np.load(INIT_NPZ)
    U = init_data["U_case2_tau0"].copy()
    U /= np.linalg.norm(U)

    log("=" * 90)
    log(f"[N=128 Case 2] フル 128×128×128 厳密スイープ: τ = 0 -> {max_tau}")
    log(f"入力初期値: {INIT_NPZ} (U_case2_tau0) | 無改変 tri_prod_fast | 乱数ゼロ")
    log("=" * 90)

    checkpoints = {
        0, 5, 10, 20, 30, 50, 75, 100, 150, 200, 300, 400, 500,
        600, 700, 800, 900, 1000, 1500, 2000, 3000, 5000, 10000
    }
    save_taus = {0, 20, 50, 100, 200, 500, 1000, 2000, max_tau}
    saved_states = {}

    prev_nrm = None
    last_jump_log = -999
    jump_count = 0
    static_streak = 0
    first_static_tau = None
    last_tau = 0

    for tau in range(0, max_tau + 1):
        last_tau = tau
        if tau == 0:
            P0 = tri_prod_fast(U)
            nrm = float(np.linalg.norm(P0))
            d1 = 0.0
        else:
            U_next, nrm = step_tri(U)
            if nrm == 0.0:
                log(f"  τ={tau:5d}: ゼロ消滅")
                saved_states[f"U_tau{tau}_zero"] = U.copy()
                break
            d1 = proj_dist(U, U_next)
            U = U_next

            if d1 < 1e-12:
                static_streak += 1
                if first_static_tau is None:
                    first_static_tau = tau
            else:
                static_streak = 0
                first_static_tau = None

        if tau in save_taus:
            saved_states[f"U_tau{tau}"] = U.copy()

        is_cp = (tau in checkpoints)
        is_jump = (prev_nrm is not None and abs(nrm - prev_nrm) > 2e-3)
        is_static_done = (stop_on_static and static_streak == 50)

        if is_cp or (is_jump and (jump_count < 60 or tau - last_jump_log >= 10)) or is_static_done:
            absU = np.abs(U)
            mask = absU > 1e-5
            nz = int(np.sum(mask))
            di = int(np.sum(np.any(mask, axis=(1, 2))))
            dj = int(np.sum(np.any(mask, axis=(0, 2))))
            dk = int(np.sum(np.any(mask, axis=(0, 1))))
            ipr = float(np.sum(absU ** 4))
            n_eff = (1.0 / ipr) if ipr > 0 else 0.0
            sv, rnk = svd_top_128(U, 6)
            sv_str = ",".join(f"{v:.4f}" for v in sv[:4])
            tag = " [★急変]" if is_jump else (" [■完全静止確定]" if is_static_done else "")
            if is_jump:
                jump_count += 1
                last_jump_log = tau
            log(
                f"  τ={tau:5d} ({time.time()-t0:6.1f}s): nz={nz:6d}, N_eff={n_eff:8.2f}, "
                f"軸=({di:3d},{dj:3d},{dk:3d}), ||P||={nrm:.6f}, d1={d1:.4f}, sv=({sv_str}; r={rnk}){tag}"
            )
            if is_jump and len(saved_states) < 16 and f"U_tau{tau}" not in saved_states:
                saved_states[f"U_tau{tau}"] = U.copy()

        prev_nrm = nrm

        if is_static_done:
            log(f"  -> τ={first_static_tau} から 50 ステップ連続 d1 < 1e-12 の完全静止固定点に到達したため終了。")
            saved_states[f"U_tau{tau}_final"] = U.copy()
            break

    saved_states[f"U_tau{last_tau}_end"] = U.copy()
    np.savez_compressed(OUT_NPZ, **saved_states)

    # 最終軸エネルギー（外側 8 軸）
    U6 = U.reshape(8, 16, 8, 16, 8, 16)
    e_out = (
        np.sum(U6 ** 2, axis=(1, 2, 3, 4, 5))
        + np.sum(U6 ** 2, axis=(0, 1, 3, 4, 5))
        + np.sum(U6 ** 2, axis=(0, 1, 2, 3, 5))
    ) / 3.0
    log("\n[最終状態の外側 8 軸エネルギー分布]")
    for a in range(8):
        log(f"  A={a}: {100.0 * e_out[a]:6.2f}%")

    elapsed = time.time() - t0
    log(f"\n完了 (最終 τ={last_tau}, 所要時間: {elapsed:.2f}s)")
    log(f"保存状態キー: {sorted(saved_states.keys())}")
    log(f"保存先: {OUT_NPZ} ({os.path.getsize(OUT_NPZ)/1024:.1f} KB)")

    with open(OUT_TXT, "w", encoding="utf-8") as f:
        f.write("\n".join(lines) + "\n")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--max-tau", type=int, default=1000)
    ap.add_argument("--no-stop-static", action="store_true")
    args = ap.parse_args()
    run_sweep(args.max_tau, stop_on_static=not args.no_stop_static)
