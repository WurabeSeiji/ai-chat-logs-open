#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Part XII 探索実験 v4（8 プロセス並列・長時間 τ = 1,000、乱数なし・機械精度）：
  v3 で「全体正規化 1 本の 64D 系では外部空間が 1 サイトへ崩壊（Winner-Take-All）する」
  ことが確定したため、外部空間を保持する局所ファイバー正規化（LINK / SITE ロック）の上で
  外部-内部 U(1) 共変傾斜角 γ を掃引し、崩壊しない真の蔵本引き込みウィンドウと
  有効ゲージ結合（sin^2 θ_W, α_3:α_2:α_1）の応答を検証する。

  [EXP-1] O_8 ⊗ M_8 + LINK ロック + 純粋 Tri (κ=1.0)：γ/π ∈ [0.00, 0.50] (21 点, τ=1,000)
  [EXP-2] O_8 ⊗ M_8 + SITE ロック + 純粋 Tri (κ=1.0)：γ/π ∈ [0.00, 0.25] (11 点, τ=1,000)
  [EXP-3] O_8 ⊗ O_8 (SM ゲージ器) + SITE ロック + κ=0.6395：γ/π ∈ [0.00, 0.50] (11 点, τ=1,000)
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


def norm_site_64_fast(U):
    """外側サイト A=0..7 ごとのファイバーノルムを 1/sqrt(8) にロック（完全ベクトル化）"""
    U6 = U.reshape(8, 8 * 8 * 8 * 8 * 8)
    nrms = np.linalg.norm(U6, axis=1, keepdims=True)
    scale = np.where(nrms > 1e-15, (1.0 / np.sqrt(8.0)) / np.maximum(nrms, 1e-15), 0.0)
    return (U6 * scale).reshape(64, 64, 64)


def norm_link_64_fast(U, link_mask):
    """O_8 外側リンク (A, C, B) ごとの内側 8x8x8 ファイバーノルムを 1/8 にロック（完全ベクトル化）"""
    U_acb = U.reshape(8, 8, 8, 8, 8, 8).transpose(0, 2, 4, 1, 3, 5)  # (A, C, B, a, b, c)
    nrms = np.linalg.norm(U_acb.reshape(8, 8, 8, 512), axis=3)  # (8, 8, 8)
    # link_mask が True かつ nrms > 1e-15 のリンクを 1/8 へスケール
    scale = np.where(link_mask & (nrms > 1e-15), (1.0 / 8.0) / np.maximum(nrms, 1e-15), 1.0)
    U_out = (U_acb * scale[:, :, :, None, None, None]).transpose(0, 3, 1, 4, 2, 5).reshape(64, 64, 64)
    n = float(np.linalg.norm(U_out))
    return U_out / n if n > 1e-15 else np.zeros_like(U_out)


def _eval_one(args):
    tag, base_kind, norm_mode, kappa, gf, n_steps = args
    gamma = float(gf) * np.pi
    U = _G_H_M8.copy() if base_kind == "M8" else _G_H_O8.copy()
    rec_len = 256
    rec_start = n_steps - rec_len
    rec_r = np.zeros(rec_len, dtype=np.float64)
    rec_nP = np.zeros(rec_len, dtype=np.float64)
    rec_tilt = np.zeros(rec_len, dtype=np.float64)
    rec_psi = np.zeros(rec_len, dtype=np.float64)
    nrm = 0.0

    for st in range(1, n_steps + 1):
        Ut = apply_link_tilt_64_fast(U, gamma, spatial_only=False)
        P = tri_prod_fast(Ut)
        nrm = float(np.linalg.norm(P))
        P_hat = P / nrm if nrm > 1e-15 else np.zeros_like(U)
        if kappa >= 0.999999:
            Un = P_hat
        else:
            Un = (1.0 - kappa) * U + kappa * P_hat

        if norm_mode == "site":
            U = norm_site_64_fast(Un)
        elif norm_mode == "link":
            U = norm_link_64_fast(Un, _G_LINK_MASK)
        else:
            nu = float(np.linalg.norm(Un))
            U = Un / nu if nu > 1e-15 else np.zeros_like(U)

        if st > rec_start:
            k = st - rec_start - 1
            r, psi, tilt, _ = kuramoto_fast(U)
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
        "gf": float(gf),
        "r_mean": float(np.mean(rec_r)),
        "r_amp": float(amp_r),
        "tilt_mean": float(np.mean(rec_tilt)),
        "nP_mean": float(np.mean(rec_nP)),
        "nP_amp": float(amp_nP),
        "p_nP": p_nP, "f_nP": f_nP, "p_r": p_r,
        "w_mean": float(np.mean(omegas)),
        "sw2": sw2, "r31": a3 / a1, "r21": a2 / a1,
    }


def fmt(r):
    ps = f"{r['p_nP'] if r['p_nP']>0 else 'q'}/{r['p_r'] if r['p_r']>0 else 'q'}"
    rstr = f"{r['r31']:.2f}:{r['r21']:.2f}:1"
    return (f"  {r['gf']:6.3f} | {r['r_mean']:7.4f} | {r['r_amp']:8.2e} | {r['tilt_mean']:7.4f} | "
            f"{r['nP_mean']:8.5f} | {r['nP_amp']:8.2e} | {ps:<7} | {r['f_nP']:<11} | "
            f"{r['w_mean']:+7.4f} | {r['sw2']:6.4f} | {rstr}")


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
    link_mask = (np.abs(O8) > 1e-12)  # (A, C, B) 64 non-zero links
    n_workers = min(8, max(1, cpu_count()))

    log("=" * 124)
    log(f"Part XII 探索実験 v4：LINK/SITE ロック上での外部-内部 U(1) 傾斜角 γ 長時間検証 (τ=1,000, workers={n_workers})")
    log("=" * 124)
    hdr = (f"  {'γ/π':>6} | {'r_mean':>7} | {'r_amp':>8} | {'tilt_m':>7} | "
           f"{'||Tri||':>8} | {'nP_amp':>8} | {'p(nP/r)':<7} | {'m/n(nP)':<11} | "
           f"{'ω_mean':>7} | {'sin2θW':>6} | {'α3:α2:α1'}")

    with Pool(processes=n_workers, initializer=_init_worker, initargs=(H_M8, H_O8, sm, link_mask)) as pool:
        # [EXP-1] O_8 ⊗ M_8 + LINK ロック + 純粋 Tri (κ=1.0)
        log("\n" + "-" * 124)
        log("[EXP-1] O_8 ⊗ M_8 + LINK ロック + 純粋 Tri (κ=1.0)：γ/π ∈ [0.00, 0.50] (21 点, τ = 1,000)")
        log("-" * 124)
        log(hdr)
        jobs1 = [("L_M8", "M8", "link", 1.0, gf, 1000) for gf in np.round(np.arange(0.00, 0.501, 0.025), 4)]
        for r in pool.map(_eval_one, jobs1):
            log(fmt(r))

        # [EXP-2] O_8 ⊗ M_8 + SITE ロック + 純粋 Tri (κ=1.0)
        log("\n" + "-" * 124)
        log("[EXP-2] O_8 ⊗ M_8 + SITE ロック + 純粋 Tri (κ=1.0)：γ/π ∈ [0.00, 0.25] (11 点, τ = 1,000)")
        log("-" * 124)
        log(hdr)
        jobs2 = [("S_M8", "M8", "site", 1.0, gf, 1000) for gf in np.round(np.arange(0.00, 0.251, 0.025), 4)]
        for r in pool.map(_eval_one, jobs2):
            log(fmt(r))

        # [EXP-3] O_8 ⊗ O_8 (SM ゲージ器) + SITE ロック + κ=0.6395 (Part IX 窓)
        log("\n" + "-" * 124)
        log("[EXP-3] O_8 ⊗ O_8 (SM ゲージ器) + SITE ロック + κ=0.6395：γ/π ∈ [0.00, 0.50] (11 点, τ = 1,000)")
        log("-" * 124)
        log(hdr)
        jobs3 = [("S_O8", "O8", "site", 0.6395, gf, 1000) for gf in np.round(np.arange(0.00, 0.501, 0.05), 4)]
        for r in pool.map(_eval_one, jobs3):
            log(fmt(r))

    log(f"\nDone in {time.time() - t0:.2f}s.")
    out_path = "results/tri_loop_part12_site_link_tilt_v4.txt"
    with open(out_path, "w", encoding="utf-8") as f:
        f.write("\n".join(lines) + "\n")
    print(f"Saved {out_path}")


if __name__ == "__main__":
    run()
