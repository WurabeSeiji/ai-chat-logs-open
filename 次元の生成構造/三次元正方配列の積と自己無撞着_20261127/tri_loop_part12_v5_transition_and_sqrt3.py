#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Part XII 精密検証 v5（8 プロセス並列・逐次ログ出力・乱数なし・機械精度）：
  v4 で発見した 2 つの非崩壊・非線形現象を精密解剖する。

  [EXP-1] O_8 ⊗ M_8 + LINK ロック + 純粋 Tri (κ=1.0)：
          臨界蔵本転移域 γ/π ∈ [0.014, 0.060]（刻み 0.002, 24 点, τ = 2,000）
          r(500) vs r_mean(2000)、r_min/r_max、周期 p (最大 64)、m/n、ω_mean/ω_std。
  [EXP-2] O_8 ⊗ O_8 (SM ゲージ器) + SITE ロック + κ = 0.6395：
          γ/π ∈ [0.00, 0.36]（刻み 0.02, 19 点, τ = 1,000）および κ 対照 3 点。
          外部 8 軸 C=0..7 の軸別ノルム比 ||U_C||/||U_0|| を厳密出力し、
          tilt_m ≈ √3 が本当に「3 軸生存＋4 軸消滅」の自発 1+3 次元縮退かを検証。
"""
import os
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["VECLIB_MAXIMUM_THREADS"] = "1"

import time
from multiprocessing import Pool, cpu_count
import numpy as np
from bm_product_algebra_tables_v0 import make_mult_table
from tri_loop_large_crystal_v0 import tri_prod_fast, tensor_prod_3d
from tri_loop_part6_scattering_chsh_v0 import build_H_and_M8
from tri_loop_part9_rg_running_v0 import build_sm12_64, measure_gauge_stiffness_64
from tri_loop_part9_lock_window_sweep_v0 import detect_period_and_freq
from tri_loop_part12_tilt_window_scan_v1 import apply_link_tilt_64_fast, kuramoto_fast, wrap_angle
from tri_loop_part12_site_link_tilt_v4 import norm_site_64_fast, norm_link_64_fast

_G_H_M8 = None
_G_H_O8 = None
_G_SM = None
_G_LINK_MASK = None


def _init_worker(H_M8, H_O8, sm, link_mask):
    global _G_H_M8, _G_H_O8, _G_SM, _G_LINK_MASK
    _G_H_M8 = H_M8
    _G_H_O8 = H_O8
    _G_SM = sm
    _G_LINK_MASK = link_mask


def _eval_exp1(gf):
    gamma = float(gf) * np.pi
    U = _G_H_M8.copy()
    n_steps = 2000
    rec_len = 512
    rec_start = n_steps - rec_len
    rec_r = np.zeros(rec_len, dtype=np.float64)
    rec_nP = np.zeros(rec_len, dtype=np.float64)
    rec_psi = np.zeros(rec_len, dtype=np.float64)
    r_500 = 0.0
    r_1000 = 0.0
    nrm = 0.0

    for st in range(1, n_steps + 1):
        Ut = apply_link_tilt_64_fast(U, gamma, spatial_only=False)
        P = tri_prod_fast(Ut)
        nrm = float(np.linalg.norm(P))
        P_hat = P / nrm if nrm > 1e-15 else np.zeros_like(U)
        U = norm_link_64_fast(P_hat, _G_LINK_MASK)
        if st == 500:
            r_500 = kuramoto_fast(U)[0]
        elif st == 1000:
            r_1000 = kuramoto_fast(U)[0]
        if st > rec_start:
            k = st - rec_start - 1
            r, psi, _, _ = kuramoto_fast(U)
            rec_r[k] = r
            rec_nP[k] = nrm
            rec_psi[k] = psi

    p_nP, _, f_nP, amp_nP = detect_period_and_freq(rec_nP, max_p=64, tol=1e-5)
    p_r, _, f_r, amp_r = detect_period_and_freq(rec_r, max_p=64, tol=1e-5)
    omegas = np.array([wrap_angle(rec_psi[i] - rec_psi[i - 1]) for i in range(1, rec_len)])
    return {
        "gf": float(gf),
        "gamma": gamma,
        "r_500": r_500,
        "r_1000": r_1000,
        "r_mean": float(np.mean(rec_r)),
        "r_min": float(np.min(rec_r)),
        "r_max": float(np.max(rec_r)),
        "r_amp": float(amp_r),
        "nP_mean": float(np.mean(rec_nP)),
        "nP_amp": float(amp_nP),
        "p_nP": p_nP, "f_nP": f_nP, "p_r": p_r,
        "w_mean": float(np.mean(omegas)),
        "w_std": float(np.std(omegas)),
    }


def _eval_exp2(args):
    gf, kappa = args
    gamma = float(gf) * np.pi
    U = _G_H_O8.copy()
    n_steps = 1000
    rec_len = 256
    rec_start = n_steps - rec_len
    rec_r = np.zeros(rec_len, dtype=np.float64)
    rec_nP = np.zeros(rec_len, dtype=np.float64)
    rec_tilt = np.zeros(rec_len, dtype=np.float64)
    nrm = 0.0

    for st in range(1, n_steps + 1):
        Ut = apply_link_tilt_64_fast(U, gamma, spatial_only=False)
        P = tri_prod_fast(Ut)
        nrm = float(np.linalg.norm(P))
        P_hat = P / nrm if nrm > 1e-15 else np.zeros_like(U)
        Un = (1.0 - kappa) * U + kappa * P_hat
        U = norm_site_64_fast(Un)
        if st > rec_start:
            k = st - rec_start - 1
            r, _, tilt, _ = kuramoto_fast(U)
            rec_r[k] = r
            rec_nP[k] = nrm
            rec_tilt[k] = tilt

    p_nP, _, f_nP, _ = detect_period_and_freq(rec_nP, max_p=64, tol=1e-5)
    p_r, _, _, _ = detect_period_and_freq(rec_r, max_p=64, tol=1e-5)

    # 外部 8 軸 C=0..7 の軸別ノルム比 ||U_C|| / ||U_0||
    U6 = U.reshape(8, 8, 8, 8, 8, 8)
    c_norms = np.array([float(np.linalg.norm(U6[:, :, C, :, :, :])) for C in range(8)])
    c_ratios = c_norms / max(c_norms[0], 1e-15)
    alive_axes = [C for C in range(1, 8) if c_ratios[C] > 0.1]

    m = measure_gauge_stiffness_64(U, _G_SM)
    a3 = 1.0 / max(m["tr3"], 1e-12)
    a2 = 1.0 / max(m["tr2"], 1e-12)
    a1 = 1.0 / max(m["tr1_mix"], 1e-12)
    sw2 = (3.0 * a1) / (3.0 * a1 + 5.0 * a2)
    return {
        "gf": float(gf),
        "kappa": float(kappa),
        "r_mean": float(np.mean(rec_r)),
        "tilt_mean": float(np.mean(rec_tilt)),
        "nP_mean": float(np.mean(rec_nP)),
        "p_nP": p_nP, "p_r": p_r, "f_nP": f_nP,
        "sw2": sw2,
        "c_ratios": c_ratios,
        "alive_axes": alive_axes,
    }


def run():
    t0 = time.time()
    os.makedirs("results", exist_ok=True)
    lines = []

    def log(s=""):
        print(s, flush=True)
        lines.append(s)

    O8 = np.array(make_mult_table(8), dtype=np.float64)
    O8n = O8 / np.linalg.norm(O8)
    H_M8, M8, _ = build_H_and_M8(O8)
    H_O8 = tensor_prod_3d(O8n, O8n)
    H_O8[0, 1, 0] += 1e-4
    H_O8 = norm_site_64_fast(H_O8)
    sm = build_sm12_64(O8)
    link_mask = (np.abs(O8) > 1e-12)
    n_workers = min(8, max(1, cpu_count()))

    log("=" * 128)
    log(f"Part XII 精密検証 v5：LINK 臨界転移 (τ=2,000) & SITE √7->√3 自発軸縮退 (τ=1,000) (workers={n_workers})")
    log("=" * 128)

    with Pool(processes=n_workers, initializer=_init_worker, initargs=(H_M8, H_O8, sm, link_mask)) as pool:
        # [EXP-1]
        log("\n" + "-" * 128)
        log("[EXP-1] O_8 ⊗ M_8 + LINK ロック + 純粋 Tri (κ=1.0)：臨界転移域 γ/π ∈ [0.014, 0.060] (刻み 0.002, τ = 2,000)")
        log("-" * 128)
        log(f"  {'γ/π':>6} | {'γ[rad]':>7} | {'r(500)':>7} | {'r(1k)':>7} | {'r_m(2k)':>7} | {'r_min':>6} | "
            f"{'r_amp':>8} | {'||Tri||':>8} | {'p(nP/r)':<7} | {'m/n(nP)':<11} | {'ω_mean':>7} | {'ω_std':>6}")
        gfs1 = np.round(np.arange(0.014, 0.0601, 0.002), 4)
        for r in pool.imap(_eval_exp1, gfs1):
            ps = f"{r['p_nP'] if r['p_nP']>0 else 'q'}/{r['p_r'] if r['p_r']>0 else 'q'}"
            log(f"  {r['gf']:6.3f} | {r['gamma']:7.4f} | {r['r_500']:7.4f} | {r['r_1000']:7.4f} | {r['r_mean']:7.4f} | "
                f"{r['r_min']:6.3f} | {r['r_amp']:8.2e} | {r['nP_mean']:8.5f} | {ps:<7} | {r['f_nP']:<11} | "
                f"{r['w_mean']:+7.4f} | {r['w_std']:6.3f}")

        # [EXP-2]
        log("\n" + "-" * 128)
        log("[EXP-2] O_8 ⊗ O_8 + SITE ロック + κ=0.6395：γ/π ∈ [0.00, 0.36] 軸別ノルム比 ||U_C||/||U_0|| (τ = 1,000)")
        log("-" * 128)
        log(f"  {'γ/π':>6} | {'κ':>6} | {'tilt_m':>7} | {'r_mean':>7} | {'p(nP/r)':<7} | {'sin2θW':>6} | {'生存軸':<14} | "
            f"C=1..7 ノルム比 (||U_C||/||U_0||)")
        jobs2 = [(gf, 0.6395) for gf in np.round(np.arange(0.00, 0.361, 0.02), 4)]
        # κ 対照 3 点 (γ/π = 0.05)
        jobs2 += [(0.05, 0.50), (0.05, 0.70), (0.05, 0.80)]
        for r in pool.imap(_eval_exp2, jobs2):
            ps = f"{r['p_nP'] if r['p_nP']>0 else 'q'}/{r['p_r'] if r['p_r']>0 else 'q'}"
            ax_str = str(r["alive_axes"])
            cr_str = " ".join(f"{x:.3f}" for x in r["c_ratios"][1:])
            log(f"  {r['gf']:6.3f} | {r['kappa']:6.4f} | {r['tilt_mean']:7.4f} | {r['r_mean']:7.4f} | {ps:<7} | "
                f"{r['sw2']:6.4f} | {ax_str:<14} | [{cr_str}]")

    log(f"\nDone in {time.time() - t0:.2f}s.")
    out_path = "results/tri_loop_part12_v5_transition_and_sqrt3.txt"
    with open(out_path, "w", encoding="utf-8") as f:
        f.write("\n".join(lines) + "\n")
    print(f"Saved {out_path}")


if __name__ == "__main__":
    run()
