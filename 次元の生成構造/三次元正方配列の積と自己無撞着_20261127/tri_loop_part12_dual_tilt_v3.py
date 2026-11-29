#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Part XII 探索実験 v3（8 プロセス並列・長時間 τ = 1,000、乱数なし・機械精度）：
  1 階 Tri(T) 骨格を守ったまま、v2 で判明した「外部のみの一方的目減りによる崩壊」を克服し、
  真の安定な蔵本引き込みウィンドウが出るかを 3 方式で検証する。

  [EXP-A] Mode A：一様内部時計回転 γ_int = 0.10π × 外部傾斜 γ_ext/π ∈ [0.00, 0.14] (τ = 1,000)
  [EXP-B] Mode B：対称双対傾斜（内部サイト偶奇 ±γ_int vs 外部リンク ±γ_ext）
                  γ_int/π = 0.10 固定で傾斜比 ρ = γ_ext / γ_int ∈ [0.50, 1.50] を掃引 (τ = 1,000)
  [EXP-C] 1 階混合 κ_1 × 外部傾斜 γ（κ_1 ∈ {0.50, 0.6395, 0.75} × γ/π ∈ [0.00, 0.30], τ = 1,000）
          （Part VIII-XI の κ_1 と今回の傾斜角 γ を合わせたとき、外部崩壊が止まり安定窓が開くか）
"""
import os
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["VECLIB_MAXIMUM_THREADS"] = "1"

import time
from multiprocessing import Pool, cpu_count
import numpy as np
from bm_product_algebra_tables_v0 import make_mult_table
from tri_loop_large_crystal_v0 import tri_prod_fast
from tri_loop_part6_scattering_chsh_v0 import build_H_and_M8, step_tri
from tri_loop_part9_rg_running_v0 import build_sm12_64, measure_gauge_stiffness_64
from tri_loop_part9_lock_window_sweep_v0 import detect_period_and_freq
from tri_loop_part12_tilt_window_scan_v1 import kuramoto_fast, wrap_angle

_A_IDX = np.arange(8)[:, None]
_B_IDX = np.arange(8)[None, :]
_SIGN_AB = np.where(_A_IDX < _B_IDX, 1.0, np.where(_A_IDX > _B_IDX, -1.0, 0.0))
_MASK_NEQ = (_A_IDX != _B_IDX)
_MASK_EQ = (_A_IDX == _B_IDX)
# 内部サイト偶奇符号 (0,2,4,6 -> +1; 1,3,5,7 -> -1)
_SIGN_PARITY = np.where((np.arange(8) % 2) == 0, 1.0, -1.0)[:, None]  # (8, 1)

_G_H = None
_G_SM = None


def _init_worker(H, sm):
    global _G_H, _G_SM
    _G_H = H
    _G_SM = sm


def apply_dual_tilt_64(U, gamma_ext, gamma_int, mode="A"):
    """
    外部リンク (A != B) に ±gamma_ext、内部対角 (A == B) に gamma_int を掛ける。
    mode="A": 内部は一様 +gamma_int
    mode="B": 内部はサイト偶奇で ±gamma_int（外部と対等に干渉）
    """
    U6 = U.reshape(8, 8, 8, 8, 8, 8)
    out = U6.copy()
    ce, se = np.cos(gamma_ext), np.sin(gamma_ext)
    ci, si = np.cos(gamma_int), np.sin(gamma_int)

    c_ab = np.where(_MASK_NEQ, ce, ci)[:, None, None, :, None]
    if mode == "A":
        s_mat = np.where(_MASK_NEQ, _SIGN_AB * se, si)
    else:
        s_mat = np.where(_MASK_NEQ, _SIGN_AB * se, _SIGN_PARITY * si)
    s_ab = s_mat[:, None, None, :, None]

    u4 = U6[:, 4, :, :, :, :]
    u5 = U6[:, 5, :, :, :, :]
    out[:, 4, :, :, :, :] = c_ab * u4 - s_ab * u5
    out[:, 5, :, :, :, :] = s_ab * u4 + c_ab * u5
    return out.reshape(64, 64, 64)


def _eval_case(args):
    tag, gamma_ext, gamma_int, kappa, mode, n_steps = args
    U = _G_H.copy()
    rec_len = 256
    rec_start = n_steps - rec_len
    rec_r = np.zeros(rec_len, dtype=np.float64)
    rec_nP = np.zeros(rec_len, dtype=np.float64)
    rec_tilt = np.zeros(rec_len, dtype=np.float64)
    rec_psi = np.zeros(rec_len, dtype=np.float64)
    tau_desync = -1
    tau_collapse = -1
    nrm = 0.0
    for st in range(1, n_steps + 1):
        Ut = apply_dual_tilt_64(U, gamma_ext, gamma_int, mode=mode)
        if kappa >= 0.999999:
            U, nrm = step_tri(Ut)
        else:
            P = tri_prod_fast(Ut)
            nrm = float(np.linalg.norm(P))
            if nrm > 1e-15:
                P_hat = P / nrm
            else:
                P_hat = np.zeros_like(U)
            Un = (1.0 - kappa) * U + kappa * P_hat
            nu = float(np.linalg.norm(Un))
            U = Un / nu if nu > 1e-15 else np.zeros_like(U)

        if tau_desync < 0 or tau_collapse < 0 or st > rec_start:
            r, psi, tilt, _ = kuramoto_fast(U)
            if tau_desync < 0 and r < 0.999:
                tau_desync = st
            if tau_collapse < 0 and (tilt < 0.5 or tilt > 20.0):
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
        "tag": tag,
        "ge": gamma_ext / np.pi,
        "gi": gamma_int / np.pi,
        "kappa": kappa,
        "r_mean": float(np.mean(rec_r)),
        "r_amp": float(amp_r),
        "tilt_mean": float(np.mean(rec_tilt)),
        "tilt_amp": float(np.max(rec_tilt) - np.min(rec_tilt)),
        "nP_mean": float(np.mean(rec_nP)),
        "p_nP": p_nP, "f_nP": f_nP,
        "p_r": p_r,
        "w_mean": float(np.mean(omegas)),
        "sw2": sw2,
        "tau_desync": tau_desync,
        "tau_collapse": tau_collapse,
    }


def fmt(r):
    ps = f"{r['p_nP'] if r['p_nP']>0 else 'q'}/{r['p_r'] if r['p_r']>0 else 'q'}"
    td = f"{r['tau_desync']:4d}" if r["tau_desync"] > 0 else "  --"
    tc = f"{r['tau_collapse']:4d}" if r["tau_collapse"] > 0 else "  --"
    return (f"  {r['tag']:<16} | {r['r_mean']:7.4f} | {r['r_amp']:8.2e} | "
            f"{r['tilt_mean']:8.4f} | {r['tilt_amp']:8.2e} | {r['nP_mean']:8.5f} | "
            f"{ps:<7} | {r['f_nP']:<11} | {r['w_mean']:+7.4f} | {r['sw2']:6.4f} | {td}/{tc}")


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

    log("=" * 128)
    log(f"Part XII 探索実験 v3：1 階 Tri(T) 骨格での双対傾斜比 (Mode A/B) & κ_1×γ 連成 長時間検証 (τ=1,000, workers={n_workers})")
    log("=" * 128)
    hdr = (f"  {'条件':<16} | {'r_mean':>7} | {'r_amp':>8} | {'tilt_m':>8} | {'tilt_amp':>8} | "
           f"{'||Tri||':>8} | {'p(nP/r)':<7} | {'m/n(nP)':<11} | {'ω_mean':>7} | {'sin2θW':>6} | {'τ_d/τ_c'}")

    with Pool(processes=n_workers, initializer=_init_worker, initargs=(H, sm)) as pool:
        # [EXP-A] Mode A: 一様内部回転 γ_int = 0.10π × 外部傾斜 γ_ext/π
        log("\n" + "-" * 128)
        log("[EXP-A] Mode A：一様内部回転 γ_int = 0.10π × 外部傾斜 γ_ext/π (純粋 1 階 Tri, τ = 1,000)")
        log("-" * 128)
        log(hdr)
        jobs_a = [(f"ge={gf:.3f}π", gf * np.pi, 0.10 * np.pi, 1.0, "A", 1000)
                  for gf in [0.00, 0.02, 0.04, 0.06, 0.08, 0.10, 0.12, 0.14]]
        for r in pool.map(_eval_case, jobs_a):
            log(fmt(r))

        # [EXP-B] Mode B: 対称双対傾斜 γ_int = 0.10π × 傾斜比 ρ = γ_ext / γ_int ∈ [0.50, 1.50]
        log("\n" + "-" * 128)
        log("[EXP-B] Mode B：対称双対傾斜 (内部 ±γ_int vs 外部 ±γ_ext), γ_int = 0.10π 固定, ρ = γ_ext/γ_int 掃引 (τ = 1,000)")
        log("-" * 128)
        log(hdr)
        rhos = [0.50, 0.70, 0.85, 0.90, 0.95, 0.98, 1.00, 1.02, 1.05, 1.10, 1.15, 1.30, 1.50]
        jobs_b = [(f"ρ={rho:.2f}", rho * 0.10 * np.pi, 0.10 * np.pi, 1.0, "B", 1000) for rho in rhos]
        for r in pool.map(_eval_case, jobs_b):
            log(fmt(r))

        # [EXP-C] 1 階混合 κ_1 × 外部傾斜 γ_ext (γ_int = 0)
        log("\n" + "-" * 128)
        log("[EXP-C] 1 階混合 κ_1 × 外部傾斜 γ_ext (κ_1 ∈ {0.50, 0.6395, 0.75}, γ_int = 0, τ = 1,000)")
        log("-" * 128)
        log(hdr)
        jobs_c = []
        for kap in [0.50, 0.6395, 0.75]:
            for gf in [0.00, 0.05, 0.10, 0.15, 0.20, 0.25, 0.30]:
                jobs_c.append((f"k={kap:.2f},g={gf:.2f}π", gf * np.pi, 0.0, kap, "A", 1000))
        for r in pool.map(_eval_case, jobs_c):
            log(fmt(r))

    log(f"\nDone in {time.time() - t0:.2f}s.")
    out_path = "results/tri_loop_part12_dual_tilt_v3.txt"
    with open(out_path, "w", encoding="utf-8") as f:
        f.write("\n".join(lines) + "\n")
    print(f"Saved {out_path}")


if __name__ == "__main__":
    run()
