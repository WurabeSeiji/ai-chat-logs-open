#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Part XII 精密スキャン v2（8 プロセス並列・長時間監査）：
  v1 で γ/π = 0.120 が τ=600 で崩壊することが判明したため、
  真の臨界傾斜角 γ_c を特定するため全域 [0.000, 0.140] を τ=600 でスキャンし、
  続いて自動特定した臨界境界近傍を τ=1,000・刻み 0.001 で高精細スキャンする。
  乱数なし・機械精度。
"""
import os
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["VECLIB_MAXIMUM_THREADS"] = "1"

import time
from multiprocessing import Pool, cpu_count
import numpy as np
from bm_product_algebra_tables_v0 import make_mult_table
from tri_loop_part6_scattering_chsh_v0 import build_H_and_M8, step_tri
from tri_loop_part9_rg_running_v0 import build_sm12_64, measure_gauge_stiffness_64
from tri_loop_part9_lock_window_sweep_v0 import detect_period_and_freq
from tri_loop_part12_tilt_window_scan_v1 import apply_link_tilt_64_fast, kuramoto_fast, wrap_angle

_G_H = None
_G_SM = None


def _init_worker(H, sm):
    global _G_H, _G_SM
    _G_H = H
    _G_SM = sm


def _eval_one(args):
    gf, n_steps = args
    gamma = float(gf) * np.pi
    U = _G_H.copy()
    rec_len = min(256, n_steps // 2)
    rec_start = n_steps - rec_len
    rec_r = np.zeros(rec_len, dtype=np.float64)
    rec_nP = np.zeros(rec_len, dtype=np.float64)
    rec_tilt = np.zeros(rec_len, dtype=np.float64)
    rec_psi = np.zeros(rec_len, dtype=np.float64)
    tau_desync = -1   # 初めて r < 0.999 になった時刻
    tau_collapse = -1 # 初めて tilt < 0.5 になった時刻
    nrm = 0.0
    for st in range(1, n_steps + 1):
        Ut = apply_link_tilt_64_fast(U, gamma, spatial_only=False)
        U, nrm = step_tri(Ut)
        if tau_desync < 0 or tau_collapse < 0 or st > rec_start:
            r, psi, tilt, _ = kuramoto_fast(U)
            if tau_desync < 0 and r < 0.999:
                tau_desync = st
            if tau_collapse < 0 and tilt < 0.5:
                tau_collapse = st
            if st > rec_start:
                k = st - rec_start - 1
                rec_r[k] = r
                rec_nP[k] = nrm
                rec_tilt[k] = tilt
                rec_psi[k] = psi

    p_nP, _, f_nP, amp_nP = detect_period_and_freq(rec_nP, max_p=64, tol=1e-5)
    p_r, _, f_r, amp_r = detect_period_and_freq(rec_r, max_p=64, tol=1e-5)
    omegas = np.array([wrap_angle(rec_psi[i] - rec_psi[i - 1]) for i in range(1, rec_len)])
    m = measure_gauge_stiffness_64(U, _G_SM)
    a3 = 1.0 / max(m["tr3"], 1e-12)
    a2 = 1.0 / max(m["tr2"], 1e-12)
    a1 = 1.0 / max(m["tr1_mix"], 1e-12)
    sw2 = (3.0 * a1) / (3.0 * a1 + 5.0 * a2)
    return {
        "gf": float(gf),
        "gamma": gamma,
        "r_mean": float(np.mean(rec_r)),
        "r_amp": float(amp_r),
        "tilt_mean": float(np.mean(rec_tilt)),
        "nP_mean": float(np.mean(rec_nP)),
        "p_nP": p_nP, "f_nP": f_nP, "amp_nP": float(amp_nP),
        "p_r": p_r,
        "w_mean": float(np.mean(omegas)),
        "sw2": sw2,
        "tau_desync": tau_desync,
        "tau_collapse": tau_collapse,
        "tr3": m["tr3"], "tr2": m["tr2"], "tr1": m["tr1_mix"],
    }


def fmt_row(r):
    ps = f"{r['p_nP'] if r['p_nP']>0 else 'q'}/{r['p_r'] if r['p_r']>0 else 'q'}"
    td = f"{r['tau_desync']:4d}" if r["tau_desync"] > 0 else "  --"
    tc = f"{r['tau_collapse']:4d}" if r["tau_collapse"] > 0 else "  --"
    return (f"  {r['gf']:6.4f} | {r['gamma']:7.4f} | {r['r_mean']:7.4f} | {r['r_amp']:8.2e} | "
            f"{r['tilt_mean']:7.4f} | {r['nP_mean']:9.5f} | {ps:<7} | {r['f_nP']:<11} | "
            f"{r['w_mean']:+7.4f} | {r['sw2']:6.4f} | {td}/{tc}")


def run():
    t0 = time.time()
    os.makedirs("results", exist_ok=True)
    lines = []

    def log(s=""):
        print(s, flush=True)
        lines.append(s)

    O8 = np.array(make_mult_table(8), dtype=np.float64)
    H, M8, normP_H = build_H_and_M8(O8)
    sm = build_sm12_64(O8)
    n_workers = min(8, max(1, cpu_count()))

    log("=" * 116)
    log(f"Part XII 精密スキャン v2：真の臨界傾斜角 γ_c 特定＆高精細長時間監査 (workers={n_workers}, 乱数なし)")
    log("=" * 116)

    hdr = (f"  {'γ/π':>6} | {'γ[rad]':>7} | {'r_mean':>7} | {'r_amp':>8} | "
           f"{'tilt_m':>7} | {'||Tri||_m':>9} | {'p(nP/r)':<7} | {'m/n(nP)':<11} | "
           f"{'ω_mean':>7} | {'sin2θW':>6} | {'τ_d/τ_c'}")

    with Pool(processes=n_workers, initializer=_init_worker, initargs=(H, sm)) as pool:
        # [SCAN-A] 全域 [0.000, 0.140] (刻み 0.005, 29 点, τ = 600)
        log("\n" + "-" * 116)
        log("[SCAN-A] 全域スキャン γ/π ∈ [0.000, 0.140] (刻み 0.005, τ = 600)")
        log("-" * 116)
        log(hdr)
        gfs_a = np.round(np.arange(0.000, 0.1401, 0.005), 4)
        res_a = pool.map(_eval_one, [(gf, 600) for gf in gfs_a])
        for r in res_a:
            log(fmt_row(r))

        # 真の臨界境界 γ_c を自動特定（最後に r_mean > 0.995 かつ tilt_mean > 1.0 を保った点）
        last_sync = 0.0
        first_fail = 0.14
        for r in res_a:
            if r["r_mean"] > 0.995 and r["tilt_mean"] > 1.0 and r["tau_collapse"] < 0:
                last_sync = r["gf"]
            elif first_fail == 0.14 and (r["r_mean"] <= 0.995 or r["tilt_mean"] <= 1.0):
                first_fail = r["gf"]
        center = 0.5 * (last_sync + first_fail)
        lo = max(0.0, round(center - 0.012, 4))
        hi = round(center + 0.012, 4)

        # [SCAN-B] 臨界境界近傍の高精細長時間スキャン (刻み 0.001, τ = 1,000)
        log("\n" + "-" * 116)
        log(f"[SCAN-B] 臨界境界近傍の高精細長時間スキャン γ/π ∈ [{lo:.4f}, {hi:.4f}] (刻み 0.001, τ = 1,000)")
        log("-" * 116)
        log(hdr)
        gfs_b = np.round(np.arange(lo, hi + 1e-9, 0.001), 4)
        res_b = pool.map(_eval_one, [(gf, 1000) for gf in gfs_b])
        for r in res_b:
            log(fmt_row(r))

    log(f"\nDone in {time.time() - t0:.2f}s.")
    out_path = "results/tri_loop_part12_tilt_window_scan_v2.txt"
    with open(out_path, "w", encoding="utf-8") as f:
        f.write("\n".join(lines) + "\n")
    print(f"Saved {out_path}")


if __name__ == "__main__":
    run()
