#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
本丸 D・Step D2 検証スクリプト v0：
内部時計 t と不変量 W の分離、および速度（ラピディティ φ_0）による
時間の遅れ（ΔΘ_B / ΔΘ_A が 1/cosh(φ_0) を示すか、1 に留まるか）の厳密検証。

設計書：思考実験_本丸D_時空xyzt読出し設計_20261203.md (§5 Step D2)
厳守条件：
  - 状態更新系 Tri(T) (64D: H = O_8 ⊗ M_8) は無改変・無パラメータ・乱数ゼロ・新規規格化ゼロ
  - 外部の反復回数 τ を物理時間 t に使わない
  - Step D1 で確立した G_2 共変 8x8 関係行列 M_bg, M_pr を使用

2π 折り返し（aliasing）を完全に防ぐ 2 通りの時計計測：
  (A) 相対位相差の直接追跡：
        δθ_0(τ) = arg( M_pr[0,0](τ) * conj(M_bg[0,0](τ)) )
        δθ_tr(τ) = arg( Tr(M_pr(τ) M_bg(τ)^†) )   (G_2 厳密不変！)
      ※ もし粒子時計と背景時計が同じ速さなら δθ(τ) は定数に収束し、
        もし時間の遅れ (1/cosh φ) があれば δθ(τ) は背景時計に対して単調ドリフトする。
  (B) 3 次写像の自明な 3 倍角を差し引いた正味の固有振動数ズレ：
        δω_bg(τ) = arg( z_bg(τ+1) / z_bg(τ)^3 )
        δω_pr(τ) = arg( z_pr(τ+1) / z_pr(τ)^3 )
      および 1 ステップ位相増分の直接比較（dθ_bg, dθ_pr）。

検証項目：
  [Test 1] 速度スイープ φ_0 ∈ {0.0, 0.1, 0.2, 0.4, 0.7, 1.0} × 2 モード
           - Mode A: 1+1D 軸重み (cosh φ_0 e_0 + sinh φ_0 e_1)
           - Mode B: 大域双曲ブースト B(φ_0) O_8
           各 φ_0 で (i) ラピディティ φ_eff の保存、(ii) 相対位相差 δθ(τ) のドリフト、
           (iii) 3 倍角残差比、および (iv) 背景ゲージの振幅変化 Δln|M_bg[0,0]|（g_00 候補）を計測。
  [Test 2] 6 種類の励起モードにおける W=0（光的）vs W≠0（有質量）の動的分離：
           - 静止スカラー P4 (δ_000)
           - 四元数 P5 (H_4)
           - 4D 光円錐候補 (t^2 = x^2+y^2+z^2, W=0)
           - 直交 2 状態 A ⊥ B (H_rel 閉包, W=0)
           - 3 状態 A+B+C (W≠0)
           - 大域励起 O_8
           各モードで (t^2/E, x^2/E, W^2/E, (t^2-x^2)/E)、δθ 収束値とドリフト、
           背景ゲージ振幅変化 Δln R_loc を τ=0..60 で計測。
"""
import os
import time
import numpy as np
from bm_product_algebra_tables_v0 import make_mult_table
from tri_loop_large_crystal_v0 import tensor_prod_3d
from tri_loop_part6_scattering_chsh_v0 import build_H_and_M8, step_tri
from tri_loop_D1_relational_axes_readout_v0 import (
    extract_relation_matrices,
    build_relational_frame_from_M,
    readout_in_frame,
    make_probe_from_outer,
    make_axis_outer,
)


def wrap(x):
    return float((x + np.pi) % (2.0 * np.pi) - np.pi)


def build_boosted_outer(O8, phi0, mode):
    if mode == "axis_weight":
        A = np.zeros_like(O8)
        A[:, 0, :] = np.cosh(phi0) * O8[:, 0, :]
        A[:, 1, :] = np.sinh(phi0) * O8[:, 1, :]
        return A
    elif mode == "hyperbolic":
        B = np.eye(8, dtype=np.float64)
        B[0, 0] = np.cosh(phi0); B[0, 1] = np.sinh(phi0)
        B[1, 0] = np.sinh(phi0); B[1, 1] = np.cosh(phi0)
        return np.einsum("pA,pCB->ACB", B, O8)
    raise ValueError(mode)


def analyze_clock_step(Mb, Mp, Mb_prev=None, Mp_prev=None):
    """
    G_2 厳密不変な時計・ラピディティ量を抽出する。
      - z_bg0 = M_bg[0, 0]（単位元成分の背景時計）
      - z_pr0 = M_pr[0, 0]（単位元成分の粒子時計）
      - tr_rel = Tr(M_pr @ M_bg^†)（全 8x8 の G_2 厳密不変な相対位相内積）
      - H_im の最大固有値 λ_1 と |M_pr[0,0]|^2 から実効ラピディティ候補
          v_eff = sqrt(Tr(H_im) / |M_pr[0,0]|^2),  phi_eff = arctanh(v_eff) (if v_eff < 1)
    """
    z_bg0 = Mb[0, 0]
    z_pr0 = Mp[0, 0]
    tr_rel = np.trace(Mp @ Mb.conj().T)

    dth_0 = float(np.angle(z_pr0 * np.conj(z_bg0))) if (abs(z_pr0) > 1e-30 and abs(z_bg0) > 1e-30) else np.nan
    dth_tr = float(np.angle(tr_rel)) if abs(tr_rel) > 1e-30 else np.nan

    M_im = Mp[1:, 1:]
    H_im = np.real(M_im.conj().T @ M_im)
    x2_tot = float(np.trace(H_im))
    t2 = float(abs(z_pr0) ** 2)
    v_eff = float(np.sqrt(x2_tot / max(t2, 1e-300))) if t2 > 1e-30 else np.inf
    phi_eff = float(np.arctanh(v_eff)) if v_eff < 1.0 - 1e-12 else np.nan

    # 3 倍角残差 δω = arg(z(τ+1) / z(τ)^3)
    dw_bg0 = np.nan
    dw_pr0 = np.nan
    ddth_tr = np.nan
    if Mb_prev is not None and Mp_prev is not None:
        zb_p = Mb_prev[0, 0]
        zp_p = Mp_prev[0, 0]
        if abs(z_bg0) > 1e-30 and abs(zb_p) > 1e-30:
            dw_bg0 = float(np.angle(z_bg0 / (zb_p ** 3)))
        if abs(z_pr0) > 1e-30 and abs(zp_p) > 1e-30:
            dw_pr0 = float(np.angle(z_pr0 / (zp_p ** 3)))
        tr_prev = np.trace(Mp_prev @ Mb_prev.conj().T)
        if abs(tr_rel) > 1e-30 and abs(tr_prev) > 1e-30:
            ddth_tr = wrap(float(np.angle(tr_rel)) - float(np.angle(tr_prev)))

    return {
        "abs_bg0": float(abs(z_bg0)),
        "abs_pr0": float(abs(z_pr0)),
        "dth_0": dth_0,
        "dth_tr": dth_tr,
        "v_eff": v_eff,
        "phi_eff": phi_eff,
        "dw_bg0": dw_bg0,
        "dw_pr0": dw_pr0,
        "ddth_tr": ddth_tr,
        "t2": t2,
        "x2_tot": x2_tot,
    }


def run():
    t0 = time.time()
    os.makedirs("results", exist_ok=True)
    lines = []

    def log(s=""):
        print(s, flush=True)
        lines.append(s)

    O8 = np.array(make_mult_table(8), dtype=np.float64)
    H, M8, _ = build_H_and_M8(O8)
    Mb_H0, _ = extract_relation_matrices(H, O8)
    R0_bg0 = float(abs(Mb_H0[0, 0]))

    log("=" * 120)
    log("本丸 D・Step D2 検証 v0：内部時計 t と不変量 W の分離、および速度 φ_0 による時間の遅れ検証")
    log(f"64D 純粋 Tri(T)（無パラメータ・乱数ゼロ・新規規格化ゼロ）, 真空基準 |M_bg[0,0]| = {R0_bg0:.8f}")
    log("=" * 120)

    eps = 0.06
    n_steps = 60

    # =========================================================================
    # [Test 1] 速度スイープ φ_0 ∈ {0.0, 0.1, 0.2, 0.4, 0.7, 1.0}
    # =========================================================================
    phis = [0.0, 0.1, 0.2, 0.4, 0.7, 1.0]
    for mode in ["axis_weight", "hyperbolic"]:
        log("\n" + "-" * 120)
        log(f"[Test 1-{mode}] ラピディティ φ_0 スイープ (ε={eps}, δθ_init=0.30, τ=0..{n_steps})")
        log("   φ_0 | 1/coshφ | v_eff(60) | φ_eff(60) | δθ_0(0)->δθ_0(60)  | Δδθ_0(20..60) | mean|δω_pr-δω_bg| | Δln|bg0|(60)")
        log("-" * 120)

        for phi0 in phis:
            A_out = build_boosted_outer(O8, phi0, mode)
            P = make_probe_from_outer(A_out, M8, phase_shift=0.30)
            U = (H + eps * P)
            U = U / np.linalg.norm(U)

            Mb_prev, Mp_prev = None, None
            dth0_hist = []
            dw_diff_hist = []
            last_info = None
            for tau in range(n_steps + 1):
                Mb, Mp = extract_relation_matrices(U, O8)
                info = analyze_clock_step(Mb, Mp, Mb_prev, Mp_prev)
                dth0_hist.append(info["dth_0"])
                if tau >= 20 and np.isfinite(info["dw_pr0"]) and np.isfinite(info["dw_bg0"]):
                    dw_diff_hist.append(abs(wrap(info["dw_pr0"] - info["dw_bg0"])))
                last_info = info
                Mb_prev, Mp_prev = Mb, Mp
                if tau < n_steps:
                    U, _ = step_tri(U)

            # τ=20..60 での δθ_0 の総変化（ドリフト有無）
            drift_20_60 = wrap(dth0_hist[60] - dth0_hist[20])
            mean_dw_diff = float(np.mean(dw_diff_hist)) if dw_diff_hist else np.nan
            dln_bg0 = float(np.log(last_info["abs_bg0"] / R0_bg0))
            inv_gamma = 1.0 / np.cosh(phi0)
            phi_str = f"{last_info['phi_eff']:9.5f}" if np.isfinite(last_info["phi_eff"]) else "      nan"
            log(
                f"  {phi0:4.1f} | {inv_gamma:7.5f} | {last_info['v_eff']:9.5f} | {phi_str} | "
                f"{dth0_hist[0]:+7.4f} -> {dth0_hist[60]:+7.4f} | {drift_20_60:+13.3e} | "
                f"     {mean_dw_diff:12.3e} | {dln_bg0:+12.5e}"
            )

    # =========================================================================
    # [Test 1b] 2 粒子同時投入（静止参照 A + 速度 φ_0 粒子 B）での内部時計比チェック
    #           単一テンソル内で静止時計 (e_0) と運動時計 (cosh φ e_0 + sinh φ e_1) を比較
    # =========================================================================
    log("\n" + "-" * 120)
    log(f"[Test 1b] 静止粒子（δ_000）vs 1+1D 速度粒子（coshφ e_0 + sinhφ e_1）の τ=1..10 詳細位相進み（φ_0=0.0 vs 0.7）")
    log("-" * 120)
    for phi0 in [0.0, 0.7]:
        A_out = build_boosted_outer(O8, phi0, "axis_weight")
        P = make_probe_from_outer(A_out, M8, phase_shift=0.30)
        U = (H + eps * P)
        U = U / np.linalg.norm(U)
        Mb_prev, Mp_prev = None, None
        log(f"\n  --- Mode A (axis_weight), φ_0 = {phi0:.1f} (1/cosh φ_0 = {1/np.cosh(phi0):.5f}) ---")
        log("   τ |    δθ_0   |   δθ_tr   |    δω_bg0   |    δω_pr0   |  δω_pr-δω_bg |  Δln|bg0|")
        for tau in range(11):
            Mb, Mp = extract_relation_matrices(U, O8)
            info = analyze_clock_step(Mb, Mp, Mb_prev, Mp_prev)
            dln_bg0 = float(np.log(info["abs_bg0"] / R0_bg0))
            if tau == 0:
                log(f"  {tau:2d} | {info['dth_0']:+9.5f} | {info['dth_tr']:+9.5f} |         --- |         --- |          --- | {dln_bg0:+10.3e}")
            else:
                ddw = wrap(info["dw_pr0"] - info["dw_bg0"])
                log(f"  {tau:2d} | {info['dth_0']:+9.5f} | {info['dth_tr']:+9.5f} | {info['dw_bg0']:+11.4e} | "
                    f"{info['dw_pr0']:+11.4e} | {ddw:+12.4e} | {dln_bg0:+10.3e}")
            Mb_prev, Mp_prev = Mb, Mp
            if tau < 10:
                U, _ = step_tri(U)

    # =========================================================================
    # [Test 2] 6 種類の励起モードにおける W=0（光的）vs W≠0（有質量）の動的分離
    # =========================================================================
    log("\n" + "-" * 120)
    log(f"[Test 2] 6 種類の励起モードにおける (t^2, x^2, W^2)、(t^2-x^2)/E、時計ズレ、背景歪みの分離（τ=60）")
    log("-" * 120)

    # 各モード構成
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

    P_d0 = make_probe_from_outer(D0, M8, phase_shift=0.30)
    P_h4 = make_probe_from_outer(H4, M8, phase_shift=0.30)
    P_null4 = make_probe_from_outer(A_null4, M8, phase_shift=0.30)
    P_glob = make_probe_from_outer(O8, M8, phase_shift=0.30)

    w_A = np.array([0.5, 1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0])
    w_B2 = np.array([0.4, 0.0, 1.0, 0.0, 0.0, 0.0, 0.0, 0.0])
    w_C3 = np.array([0.2, 0.0, 0.0, 0.0, 1.0, 0.0, 0.5, 0.0])
    P_A = make_probe_from_outer(make_axis_outer(O8, w_A), M8, phase_shift=0.20)
    P_B2 = make_probe_from_outer(make_axis_outer(O8, w_B2), M8, phase_shift=0.90)
    P_C3 = make_probe_from_outer(make_axis_outer(O8, w_C3), M8, phase_shift=1.70)

    modes = [
        ("M1: 静止スカラー P4 (δ_000)", H + eps * P_d0),
        ("M2: 四元数局在 P5 (H_4)", H + eps * P_h4),
        ("M3: 4D光円錐候補 (t²=x², W=0)", H + eps * P_null4),
        ("M4: 直交 2 状態 A⊥B (H_rel閉包)", H + eps * P_A + eps * P_B2),
        ("M5: 3 状態 A+B+C (W≠0)", H + eps * P_A + eps * P_B2 + 0.5 * eps * P_C3),
        ("M6: 大域励起 O_8", H + eps * P_glob),
    ]

    log("  モード                          | rk |  t²/E   |  x²/E   |  W²/E   | (t²-x²)/E | δθ_tr(0)->(60)    | Δδθ(20..60) | Δln|bg0|(60)")
    for label, U0 in modes:
        U = U0 / np.linalg.norm(U0)
        dth_tr_0 = None
        dth_tr_20 = None
        dth_tr_60 = None
        last_rd = None
        last_info = None
        for tau in range(n_steps + 1):
            if tau in (0, 20, 60):
                Mb, Mp = extract_relation_matrices(U, O8)
                fr = build_relational_frame_from_M(O8, Mp)
                rd = readout_in_frame(O8, Mb, Mp, fr)
                info = analyze_clock_step(Mb, Mp)
                if tau == 0:
                    dth_tr_0 = info["dth_tr"]
                elif tau == 20:
                    dth_tr_20 = info["dth_tr"]
                elif tau == 60:
                    dth_tr_60 = info["dth_tr"]
                    last_rd = rd
                    last_info = info
            if tau < n_steps:
                U, _ = step_tri(U)

        drift = wrap(dth_tr_60 - dth_tr_20)
        dln_bg0 = float(np.log(last_info["abs_bg0"] / R0_bg0))
        lor = last_rd["t2_frac"] - last_rd["x2_frac"]
        log(
            f"  {label:30s} | {last_rd['rank']:2d} | {last_rd['t2_frac']:7.5f} | {last_rd['x2_frac']:7.5f} | "
            f"{last_rd['W2_frac']:7.5f} | {lor:+9.5f} | {dth_tr_0:+7.4f}->{dth_tr_60:+7.4f} | "
            f"{drift:+11.3e} | {dln_bg0:+11.4e}"
        )

    log(f"\nElapsed: {time.time() - t0:.2f} s")
    out_path = "results/tri_loop_D2_clock_dilation_and_W_separation_v0.txt"
    with open(out_path, "w", encoding="utf-8") as f:
        f.write("\n".join(lines) + "\n")
    log(f"Saved log to {out_path}")


if __name__ == "__main__":
    run()
