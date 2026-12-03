#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
N = 128 (O_8 ⊗ H_4 ⊗ H_4 = 8 × 16) 厳密初期データ生成スクリプト v0：
N = 64 (tri_loop_n64_tau10000_sweep_save_v0.py) の Case 2 初期データ生成手順と
サイズ指定（64 = O_8 ⊗ O_8 -> 128 = O_8 ⊗ (H_4 ⊗ H_4)）以外を 100% 厳密に一致させ、
高速化・圧縮・近似・乱数を一切使わず、無改変フル 128×128×128 の tri_prod_fast で
200 ステップ発展および SVD 再構成（Case 2 初期値 U_tau0）を取得・保存する。

保存先：
  - results/tri_loop_n128_case2_init_exact.npz
      (U_raw_200, U_case2_tau0, outer_8, inner_16, sv_top10)
  - results/tri_loop_n128_case2_init_exact.txt
"""

import os
import time
import numpy as np

from bm_product_algebra_tables_v0 import make_mult_table
from tri_loop_large_crystal_v0 import tri_prod_fast, tensor_prod_3d, proj_dist


OUT_NPZ = "results/tri_loop_n128_case2_init_exact.npz"
OUT_TXT = "results/tri_loop_n128_case2_init_exact.txt"


def step_tri(U):
    P = tri_prod_fast(U)
    nrm = float(np.linalg.norm(P))
    if nrm < 1e-15:
        return np.zeros_like(U), 0.0
    return P / nrm, nrm


def main():
    t0 = time.time()
    os.makedirs("results", exist_ok=True)
    lines = []

    def log(s=""):
        print(s, flush=True)
        lines.append(s)

    log("=" * 90)
    log("N = 128 (O_8 ⊗ H_4 ⊗ H_4) 厳密初期データ生成（無改変フル 128×128×128 tri_prod_fast）")
    log("N = 64 (tri_loop_n64_tau10000_sweep_save_v0.py) とサイズ以外 100% 同一手順・乱数ゼロ")
    log("=" * 90)

    O8 = np.array(make_mult_table(8), dtype=np.float64)
    H4 = np.array(make_mult_table(4), dtype=np.float64)
    H16 = tensor_prod_3d(H4, H4)  # 16×16×16 厳密周期2結晶

    # 念のため H16 の厳密周期2結晶性を検算
    p1_16 = tri_prod_fast(H16)
    p2_16 = tri_prod_fast(p1_16)
    d_p2 = proj_dist(H16, p2_16)
    log(f"[検算] H16 = H4 ⊗ H4 (16^3) 周期2距離 d(H16, Tri^2(H16)) = {d_p2:.3e}")

    T0 = tensor_prod_3d(O8, H16)  # 128×128×128
    U = T0.copy()
    U[0, 1, 0] += 1e-4
    U /= np.linalg.norm(U)

    log(f"[初期結晶] shape={U.shape}, ||U||={np.linalg.norm(U):.12f}, nz(>1e-5)={int(np.sum(np.abs(U) > 1e-5))}")
    log("200 ステップ厳密発展開始 (0 -> 200)...")

    report_steps = {1, 2, 5, 10, 20, 40, 60, 80, 100, 120, 140, 160, 180, 200}
    for s in range(1, 201):
        ts = time.time()
        U_next, nrm = step_tri(U)
        dt = time.time() - ts
        if s in report_steps:
            d1 = proj_dist(U, U_next)
            absU = np.abs(U_next)
            nz = int(np.sum(absU > 1e-5))
            ipr = float(np.sum(absU ** 4))
            neff = (1.0 / ipr) if ipr > 0 else 0.0
            log(
                f"  step={s:3d} ({dt:5.2f}s/step, 累計 {time.time()-t0:6.1f}s): "
                f"nz={nz:6d}, N_eff={neff:8.2f}, ||P||={nrm:.8f}, d1={d1:.4f}"
            )
        U = U_next

    U_raw_200 = U.copy()

    # 外側 8^3 (=512) × 内側 16^3 (=4096) の厳密 SVD 再構成（N=64 Case 2 と完全同一手順）
    log("\n[SVD 再構成] 外側 (8^3=512) × 内側 (16^3=4096) の厳密 SVD 実行中...")
    H6 = U_raw_200.reshape(8, 16, 8, 16, 8, 16).transpose(0, 2, 4, 1, 3, 5).reshape(512, 4096)
    Uu, sv, Vtv = np.linalg.svd(H6, full_matrices=False)
    sv_str = ", ".join(f"{v:.8e}" for v in sv[:6])
    log(f"  特異値上位 6 本: [{sv_str}]")

    outer = Uu[:, 0].reshape(8, 8, 8)
    inner = Vtv[0, :].reshape(16, 16, 16)
    d_o8 = proj_dist(outer, O8)
    log(f"  外側 8^3 vs O_8 射影距離: d(outer, O_8) = {d_o8:.3e}")
    log(f"  内側 16^3 nz(>1e-5) = {int(np.sum(np.abs(inner) > 1e-5))}")

    U_case2_tau0 = tensor_prod_3d(outer, inner)
    U_case2_tau0 /= np.linalg.norm(U_case2_tau0)

    # τ=0 時点の 1 ステップ検算
    P0 = tri_prod_fast(U_case2_tau0)
    nrm0 = float(np.linalg.norm(P0))
    nz0 = int(np.sum(np.abs(U_case2_tau0) > 1e-5))
    neff0 = float(1.0 / np.sum(U_case2_tau0 ** 4))
    log(
        f"[Case 2 初期値 U_case2_tau0] shape={U_case2_tau0.shape}, "
        f"nz={nz0}, N_eff={neff0:.2f}, ||P(τ=0)||={nrm0:.8f}"
    )

    np.savez_compressed(
        OUT_NPZ,
        U_raw_200=U_raw_200,
        U_case2_tau0=U_case2_tau0,
        outer_8=outer,
        inner_16=inner,
        sv_top10=sv[:10],
    )
    elapsed = time.time() - t0
    log(f"\n完了 (総所要時間: {elapsed:.2f}s)")
    log(f"保存先: {OUT_NPZ} ({os.path.getsize(OUT_NPZ)/1024:.1f} KB)")

    with open(OUT_TXT, "w", encoding="utf-8") as f:
        f.write("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
