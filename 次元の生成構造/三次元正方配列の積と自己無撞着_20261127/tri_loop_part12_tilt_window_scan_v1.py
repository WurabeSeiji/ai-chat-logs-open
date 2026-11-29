#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Part XII 精密スキャン v1：
  外部-内部 U(1) 共変傾斜接続 Tri_γ(T) の臨界引き込みウィンドウ高精度・長時間監査
  （完全ベクトル化・乱数なし・機械精度、τ = 600〜2,000）。

検証項目：
  [DIAG-0] v0 で全外部リンク (EXP-3) と 3D 空間軸限定 (EXP-3b) が 6 桁一致した原因の診断
           （H = O_8 ⊗ M_8 の C=0..7 チャネル別ノルムと {4,5} 分布、およびベクトル化一致確認）
  [SCAN-1] 臨界引き込みウィンドウ γ/π ∈ [0.120, 0.210]（刻み 0.002, 46 点, τ = 600）：
           - 蔵本秩序パラメータ r_mean, r_amp
           - 実効外部/内部比 tilt_mean, ||Tri||_mean
           - 周期 p (最大 64) と有理周波数 m/n（アーノルドの舌検出）
           - 内部時計角速度 ω_mean と傾斜角比 ω/γ
           - SM ゲージ剛性（sin^2 θ_W, α_3:α_2:α_1）の応答
  [SCAN-2] 直交傾斜 γ/π = 0.500 近傍 [0.480, 0.520]（刻み 0.002, 21 点, τ = 600）の孤立窓監査
  [SCAN-3] SCAN-1/2 の主要点に対する長時間検証（τ = 2,000）：過渡減衰 vs 真のアトラクタ判定
"""
import os
import time
import numpy as np
from bm_product_algebra_tables_v0 import make_mult_table
from tri_loop_part6_scattering_chsh_v0 import build_H_and_M8, step_tri, site_observables
from tri_loop_part9_rg_running_v0 import build_sm12_64, measure_gauge_stiffness_64
from tri_loop_part9_lock_window_sweep_v0 import detect_period_and_freq


# 事前計算マスク (8, 8): A < B -> +1, A > B -> -1, A == B -> 0
_A_IDX = np.arange(8)[:, None]
_B_IDX = np.arange(8)[None, :]
_SIGN_AB = np.where(_A_IDX < _B_IDX, 1.0, np.where(_A_IDX > _B_IDX, -1.0, 0.0))  # (8, 8)
_MASK_NEQ = (_A_IDX != _B_IDX)  # (8, 8)


def apply_link_tilt_64_fast(U, gamma, spatial_only=False):
    """
    apply_link_tilt_64 の完全ベクトル化版（v0 と機械精度一致）。
    U: (64, 64, 64) -> (8, 8, 8, 8, 8, 8) = (A, a, C, b, B, c)
    """
    U6 = U.reshape(8, 8, 8, 8, 8, 8)
    out = U6.copy()
    c = np.cos(gamma)
    s = np.sin(gamma)
    # s_ab: (8, 1, 1, 8, 1) にブロードキャスト
    # A != B で c*u4 - sign*s*u5, sign*s*u4 + c*u5
    c_ab = np.where(_MASK_NEQ, c, 1.0)[:, None, None, :, None]
    s_ab = (_SIGN_AB * s)[:, None, None, :, None]
    if not spatial_only:
        u4 = U6[:, 4, :, :, :, :]
        u5 = U6[:, 5, :, :, :, :]
        out[:, 4, :, :, :, :] = c_ab * u4 - s_ab * u5
        out[:, 5, :, :, :, :] = s_ab * u4 + c_ab * u5
    else:
        u4 = U6[:, 4, 1:4, :, :, :]
        u5 = U6[:, 5, 1:4, :, :, :]
        out[:, 4, 1:4, :, :, :] = c_ab * u4 - s_ab * u5
        out[:, 5, 1:4, :, :, :] = s_ab * u4 + c_ab * u5
    return out.reshape(64, 64, 64)


def kuramoto_fast(U):
    """全 8 サイトの内部時計位相・蔵本秩序パラメータ r・外部/内部比を高速抽出"""
    U6 = U.reshape(8, 8, 8, 8, 8, 8)
    # 対角サイト s=0..7 の blk_bg = U6[s, :, 0, :, s, :]
    idx = np.arange(8)
    blk = U6[idx, :, 0, 0, idx, :]  # (8, 8, 8) = (s, a, c)
    c0 = 0.5 * (blk[:, 4, 4] + blk[:, 5, 5])
    cJ = 0.5 * (blk[:, 5, 4] - blk[:, 4, 5])
    phis = np.arctan2(cJ, c0)
    z = np.mean(np.exp(1j * phis))
    r_order = float(np.abs(z))
    psi = float(np.angle(z))
    n_int = float(np.linalg.norm(U6[:, :, 0, :, :, :]))
    n_ext = float(np.linalg.norm(U6[:, :, 1:, :, :, :]))
    tilt_ratio = n_ext / max(n_int, 1e-15)
    return r_order, psi, tilt_ratio, phis


def wrap_angle(x):
    return float((x + np.pi) % (2.0 * np.pi) - np.pi)


def run_gamma_point(H, gamma, n_steps, sm, spatial_only=False):
    U = H.copy()
    rec_len = min(256, n_steps // 2)
    rec_start = n_steps - rec_len
    rec_r = np.zeros(rec_len, dtype=np.float64)
    rec_nP = np.zeros(rec_len, dtype=np.float64)
    rec_tilt = np.zeros(rec_len, dtype=np.float64)
    rec_psi = np.zeros(rec_len, dtype=np.float64)
    rec_r_early = 0.0
    nrm = 0.0
    for st in range(n_steps):
        Ut = apply_link_tilt_64_fast(U, gamma, spatial_only=spatial_only)
        U, nrm = step_tri(Ut)
        if st == n_steps // 3:
            rec_r_early = kuramoto_fast(U)[0]
        if st >= rec_start:
            k = st - rec_start
            r, psi, tilt, _ = kuramoto_fast(U)
            rec_r[k] = r
            rec_nP[k] = nrm
            rec_tilt[k] = tilt
            rec_psi[k] = psi

    p_nP, _, f_nP, amp_nP = detect_period_and_freq(rec_nP, max_p=64, tol=1e-5)
    p_r, _, f_r, amp_r = detect_period_and_freq(rec_r, max_p=64, tol=1e-5)
    omegas = np.array([wrap_angle(rec_psi[i] - rec_psi[i - 1]) for i in range(1, rec_len)])
    w_mean = float(np.mean(omegas))
    w_std = float(np.std(omegas))

    # ゲージ剛性測定
    m = measure_gauge_stiffness_64(U, sm)
    a3 = 1.0 / max(m["tr3"], 1e-12)
    a2 = 1.0 / max(m["tr2"], 1e-12)
    a1 = 1.0 / max(m["tr1_mix"], 1e-12)
    sw2 = (3.0 * a1) / (3.0 * a1 + 5.0 * a2)
    return {
        "r_mean": float(np.mean(rec_r)),
        "r_min": float(np.min(rec_r)),
        "r_max": float(np.max(rec_r)),
        "r_amp": float(amp_r),
        "r_early": rec_r_early,
        "tilt_mean": float(np.mean(rec_tilt)),
        "nP_mean": float(np.mean(rec_nP)),
        "p_nP": p_nP, "f_nP": f_nP, "amp_nP": float(amp_nP),
        "p_r": p_r, "f_r": f_r,
        "w_mean": w_mean, "w_std": w_std,
        "sw2": sw2, "tr3": m["tr3"], "tr2": m["tr2"], "tr1": m["tr1_mix"],
        "r31": a3 / a1, "r21": a2 / a1,
        "rec_r": rec_r, "rec_nP": rec_nP, "rec_tilt": rec_tilt,
    }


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

    log("=" * 108)
    log("Part XII 精密スキャン v1：外部-内部 U(1) 共変傾斜接続 Tri_γ(T) の臨界ウィンドウ・長時間監査")
    log("=" * 108)

    # ==================================================================
    # [DIAG-0] C=0..7 のノルム分布とベクトル化の一致検証
    # ==================================================================
    log("\n" + "-" * 108)
    log("[DIAG-0] 真空基底 H = O_8 ⊗ M_8 の C=0..7 チャネル別ノルムと {4,5} 成分診断")
    log("-" * 108)
    H6 = H.reshape(8, 8, 8, 8, 8, 8)
    for C in range(8):
        n_all = float(np.linalg.norm(H6[:, :, C, :, :, :]))
        n_45 = float(np.linalg.norm(H6[:, 4:6, C, :, :, :]))
        # A != B のみ
        sub = H6[:, 4:6, C, :, :, :].copy()
        for A in range(8):
            sub[A, :, :, A, :] = 0.0
        n_45_neq = float(np.linalg.norm(sub))
        log(f"  C={C}: ||H_C||={n_all:.6f}, ||H_C(a∈4,5)||={n_45:.6f}, ||H_C(a∈4,5, A!=B)||={n_45_neq:.6f}")

    # 1 ステップでの全リンク傾斜 vs 3D 軸限定傾斜の差分チェック
    U_full_1, n1 = step_tri(apply_link_tilt_64_fast(H, 0.16 * np.pi, spatial_only=False))
    U_3d_1, n2 = step_tri(apply_link_tilt_64_fast(H, 0.16 * np.pi, spatial_only=True))
    diff_1 = float(np.linalg.norm(U_full_1 - U_3d_1))
    log(f"  1 ステップ比較 (γ=0.16π): ||U_full - U_3d|| = {diff_1:.6e}, ||Tri_full||={n1:.8f}, ||Tri_3d||={n2:.8f}")

    # 真空基底 H の SM ゲージ剛性
    m0 = measure_gauge_stiffness_64(H, sm)
    log(f"  真空基底 H のゲージ剛性: tr3={m0['tr3']:.6f}, tr2={m0['tr2']:.6f}, tr1_mix={m0['tr1_mix']:.6f}")

    # ==================================================================
    # [SCAN-1] 臨界引き込みウィンドウ γ/π ∈ [0.120, 0.210] (刻み 0.002, τ=600)
    # ==================================================================
    log("\n" + "-" * 108)
    log("[SCAN-1] 臨界引き込みウィンドウ γ/π ∈ [0.120, 0.210] 高精度スキャン (刻み 0.002, τ = 600)")
    log("-" * 108)
    log(f"  {'γ/π':>6} | {'γ[rad]':>7} | {'r_mean':>7} | {'r_amp':>8} | {'tilt_m':>7} | {'||Tri||_m':>9} | {'p(nP/r)':<9} | {'m/n(nP)':<8} | {'ω_mean':>8} | {'sin2θW':>7} | {'tr3/tr2/tr1'}")
    scan1_data = {}
    gfs_1 = np.round(np.arange(0.120, 0.2101, 0.002), 4)
    interesting_gfs = []
    for gf in gfs_1:
        gamma = float(gf) * np.pi
        res = run_gamma_point(H, gamma, 600, sm, spatial_only=False)
        ps = f"{res['p_nP'] if res['p_nP']>0 else 'q'}/{res['p_r'] if res['p_r']>0 else 'q'}"
        tstr = f"{res['tr3']:.3f}/{res['tr2']:.3f}/{res['tr1']:.3f}"
        log(f"  {gf:6.3f} | {gamma:7.4f} | {res['r_mean']:7.4f} | {res['r_amp']:8.2e} | {res['tilt_mean']:7.4f} | "
            f"{res['nP_mean']:9.5f} | {ps:<9} | {res['f_nP']:<8} | {res['w_mean']:+8.4f} | {res['sw2']:7.4f} | {tstr}")
        scan1_data[f"r_{int(round(gf*1000))}"] = res["rec_r"]
        scan1_data[f"nP_{int(round(gf*1000))}"] = res["rec_nP"]
        if res["p_nP"] >= 3 or (0.135 <= gf <= 0.195 and res["tilt_mean"] > 0.1):
            interesting_gfs.append((gf, res["p_nP"], res["r_mean"], res["tilt_mean"]))

    # ==================================================================
    # [SCAN-2] 直交傾斜 γ/π = 0.500 近傍 [0.480, 0.520] (刻み 0.002, τ=600)
    # ==================================================================
    log("\n" + "-" * 108)
    log("[SCAN-2] 直交傾斜 γ/π = 0.500 近傍 [0.480, 0.520] 高精度スキャン (刻み 0.002, τ = 600)")
    log("-" * 108)
    log(f"  {'γ/π':>6} | {'γ[rad]':>7} | {'r_mean':>7} | {'r_amp':>8} | {'tilt_m':>7} | {'||Tri||_m':>9} | {'p(nP/r)':<9} | {'m/n(nP)':<8} | {'ω_mean':>8} | {'sin2θW':>7}")
    for gf in np.round(np.arange(0.480, 0.5201, 0.002), 4):
        gamma = float(gf) * np.pi
        res = run_gamma_point(H, gamma, 600, sm, spatial_only=False)
        ps = f"{res['p_nP'] if res['p_nP']>0 else 'q'}/{res['p_r'] if res['p_r']>0 else 'q'}"
        log(f"  {gf:6.3f} | {gamma:7.4f} | {res['r_mean']:7.4f} | {res['r_amp']:8.2e} | {res['tilt_mean']:7.4f} | "
            f"{res['nP_mean']:9.5f} | {ps:<9} | {res['f_nP']:<8} | {res['w_mean']:+8.4f} | {res['sw2']:7.4f}")

    # ==================================================================
    # [SCAN-3] 主要点に対する長時間検証 (τ = 2,000)：過渡減衰 vs 安定アトラクタ
    # ==================================================================
    log("\n" + "-" * 108)
    log("[SCAN-3] 主要点に対する超長時間検証 (τ = 2,000)：過渡減衰か真の安定引き込みか")
    log("-" * 108)
    long_targets = [0.136, 0.140, 0.150, 0.160, 0.170, 0.176, 0.180, 0.186, 0.192, 0.500]
    log(f"  {'γ/π':>6} | {'r(667)':>7} | {'r_m(2k)':>7} | {'r_amp':>8} | {'tilt_m':>7} | {'||Tri||_m':>9} | {'p(nP/r)':<9} | {'m/n(nP)':<8} | {'ω_mean':>8} | {'ω_std':>7}")
    for gf in long_targets:
        gamma = float(gf) * np.pi
        res = run_gamma_point(H, gamma, 2000, sm, spatial_only=False)
        ps = f"{res['p_nP'] if res['p_nP']>0 else 'q'}/{res['p_r'] if res['p_r']>0 else 'q'}"
        log(f"  {gf:6.3f} | {res['r_early']:7.4f} | {res['r_mean']:7.4f} | {res['r_amp']:8.2e} | {res['tilt_mean']:7.4f} | "
            f"{res['nP_mean']:9.5f} | {ps:<9} | {res['f_nP']:<8} | {res['w_mean']:+8.4f} | {res['w_std']:7.4f}")

    np.savez("results/tri_loop_part12_tilt_window_scan_v1.npz", **scan1_data)
    log(f"\nDone in {time.time() - t0:.2f}s.")
    out_path = "results/tri_loop_part12_tilt_window_scan_v1.txt"
    with open(out_path, "w", encoding="utf-8") as f:
        f.write("\n".join(lines) + "\n")
    print(f"Saved {out_path}")


if __name__ == "__main__":
    run()
