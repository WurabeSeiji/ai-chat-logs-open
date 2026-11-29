#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Part XII 探索実験 v0：
  「内部と外部を繋ぐ傾斜比（[外部長さ次元] : [内部状態長さ次元]）」と
  蔵本モデル型位相引き込み（調和振動・アトラクタ・減衰振動・非同期）の直接検証。
乱数なし・機械精度（64D: O_8^ext ⊗ M_8）。

検証項目：
  [EXP-1] 初期 U(1) 空間傾斜（外部リンク A!=B に内部 {4,5} 位相回転 γ を付与）の
          純粋 Tri(T) 発展（任意パラメータなし）：
          各サイト s=0..7 の内部時計位相 φ_s(τ)、蔵本秩序パラメータ r(τ)、
          実効位相差勾配の挙動と臨界傾斜角 γ_c の検出。
  [EXP-2] 外部空間伝播 (C!=0) vs 内部自己時計 (C=0) の傾斜比 tan(θ) = ||U_ext|| / ||U_int||：
          純粋 Tri(T) 発展で実効傾斜比 tan(θ_eff(τ)) がアトラクタへ収束するか、
          また初期位相差・局所質量差に対する蔵本同期ウィンドウが出るかを検証。
  [EXP-3] 離散共変接続 Tri_γ(T)（毎ステップの外部空間リンクに傾斜角 γ の U(1) 接続を適用）：
          γ ∈ [0, π] を掃引し、秩序パラメータ r(τ)、内部角速度 ω(γ)、
          周期・調和振動・減衰振動・引き込みウィンドウの相図を取得。
"""
import os
import time
import numpy as np
from bm_product_algebra_tables_v0 import make_mult_table
from tri_loop_large_crystal_v0 import tri_prod_fast, tensor_prod_3d
from tri_loop_part6_scattering_chsh_v0 import build_H_and_M8, step_tri, site_observables


def wrap_angle(x):
    return float((x + np.pi) % (2.0 * np.pi) - np.pi)


def make_u1_rot_8(gamma):
    """内部 {4,5} 面の U(1) 回転行列 R(gamma) (8x8)"""
    R = np.eye(8, dtype=np.float64)
    c, s = np.cos(gamma), np.sin(gamma)
    R[4, 4] = c
    R[4, 5] = -s
    R[5, 4] = s
    R[5, 5] = c
    return R


def apply_link_tilt_64(U, gamma, mode="signed_diff"):
    """
    64D テンソル U (8,8,8,8,8,8) = (A,a, C,b, B,c) の外部空間リンク (A != B) に
    内部 {4,5} の U(1) 傾斜角 γ を掛ける（離散 U(1) ゲージ接続）。
    mode:
      - "signed_diff": A < B なら +γ、A > B なら -γ（向き付きリンク、反エルミート型）
      - "spatial_C":   C in {1,2,3} (3次元空間軸) かつ A != B に +γ（A<B）/ -γ（A>B）
      - "site_phase":  各サイト s に位相 s*gamma を掛ける局所ゲージ変換（対照テスト用）
    """
    U6 = U.reshape(8, 8, 8, 8, 8, 8).copy()
    out = U6.copy()
    if mode == "site_phase":
        for A in range(8):
            RA = make_u1_rot_8(A * gamma)
            for B in range(8):
                RB = make_u1_rot_8(-B * gamma)
                # (a, b, c) -> RA @ ... @ RB^T
                out[A, :, :, :, B, :] = np.einsum(
                    "pa,aMbc,qc->pMbq", RA, U6[A, :, :, :, B, :], RB
                )
        return out.reshape(64, 64, 64)

    Rp = make_u1_rot_8(gamma)
    Rm = make_u1_rot_8(-gamma)
    for A in range(8):
        for B in range(8):
            if A == B:
                continue
            R = Rp if A < B else Rm
            if mode == "signed_diff":
                out[A, :, :, :, B, :] = np.einsum(
                    "pa,aMbc->pMbc", R, U6[A, :, :, :, B, :]
                )
            elif mode == "spatial_C":
                for C in [1, 2, 3]:
                    out[A, :, C, :, B, :] = np.einsum(
                        "pa,abc->pbc", R, U6[A, :, C, :, B, :]
                    )
    return out.reshape(64, 64, 64)


def kuramoto_observables(U):
    """全 8 サイトの内部時計位相 φ_s、蔵本秩序パラメータ r、背景エネルギー分散、外部/内部ノルム比"""
    U6 = U.reshape(8, 8, 8, 8, 8, 8)
    phis = np.zeros(8, dtype=np.float64)
    ebgs = np.zeros(8, dtype=np.float64)
    for s in range(8):
        eb, _, th = site_observables(U, s)
        ebgs[s] = eb
        phis[s] = th
    z = np.mean(np.exp(1j * phis))
    r_order = float(np.abs(z))
    psi = float(np.angle(z))
    # 内部時計 (C=0, A=B) vs 外部空間リンク (C!=0) のノルム比 (実効傾斜比)
    n_int = float(np.linalg.norm(U6[:, :, 0, :, :, :]))
    n_ext = float(np.linalg.norm(U6[:, :, 1:, :, :, :]))
    tilt_ratio = n_ext / max(n_int, 1e-15)
    return {
        "phis": phis,
        "ebgs": ebgs,
        "r": r_order,
        "psi": psi,
        "tilt_ratio": tilt_ratio,
        "ebg_std": float(np.std(ebgs) / max(np.mean(ebgs), 1e-15)),
    }


def classify_series(vals, tol=1e-6):
    """時系列の末尾から振動型（固定点/周期p/準周期・振動）を判定"""
    arr = np.asarray(vals, dtype=np.float64)
    amp = float(np.max(arr) - np.min(arr))
    if amp < tol:
        return "fixed", 1, amp
    # 周期検出 (p=2..32)
    n = len(arr)
    for p in range(2, min(33, n // 2)):
        if np.max(np.abs(arr[-p:] - arr[-2 * p : -p])) < tol * max(1.0, amp):
            return f"per-{p}", p, amp
    return "osc/qp", 0, amp


def run():
    t0 = time.time()
    os.makedirs("results", exist_ok=True)
    lines = []

    def log(s=""):
        print(s, flush=True)
        lines.append(s)

    O8 = np.array(make_mult_table(8), dtype=np.float64)
    H, M8, normP_H = build_H_and_M8(O8)
    obs0 = kuramoto_observables(H)

    log("=" * 96)
    log("Part XII 探索実験 v0：外部-内部傾斜比と蔵本型位相引き込みウィンドウの監査 (64D, 乱数なし)")
    log("=" * 96)
    log(f"  真空基底 H = O_8 ⊗ M_8: ||Tri(H)||={normP_H:.6f}, r_0={obs0['r']:.6f}, "
        f"tilt_ratio(||ext||/||int||)={obs0['tilt_ratio']:.6f} (理論 √7={np.sqrt(7):.6f})")

    # ==================================================================
    # [EXP-1] 初期 U(1) 空間傾斜 γ の純粋 Tri(T) 発展（任意パラメータなし）
    # ==================================================================
    log("\n" + "-" * 96)
    log("[EXP-1] 初期 U(1) 空間傾斜（A!=B リンクに内部位相角 γ 付与）の純粋 Tri(T) 発展 (τ=80)")
    log("-" * 96)
    log(f"  {'γ/π':>6} | {'r(0)':>7} | {'r(20)':>7} | {'r(80)':>7} | {'tilt(80)':>9} | {'||Tri||(80)':>11} | {'ω_mean':>9} | {'型(r)':<8} | {'amp(r)':>9}")
    gammas_1 = [0.0, 0.05, 0.10, 0.15, 0.20, 0.25, 0.30, 0.35, 0.40, 0.45, 0.50, 0.60, 0.75, 1.00]
    for gf in gammas_1:
        gamma = gf * np.pi
        U = apply_link_tilt_64(H, gamma, mode="signed_diff")
        U /= np.linalg.norm(U)
        r0 = kuramoto_observables(U)["r"]
        rs = []
        psis = []
        r20 = 0.0
        nrm = 0.0
        for st in range(1, 81):
            U, nrm = step_tri(U)
            ob = kuramoto_observables(U)
            rs.append(ob["r"])
            psis.append(ob["psi"])
            if st == 20:
                r20 = ob["r"]
        obf = kuramoto_observables(U)
        omegas = [wrap_angle(psis[i] - psis[i - 1]) for i in range(40, 80)]
        w_mean = float(np.mean(omegas))
        kind, _, amp_r = classify_series(rs[40:])
        log(f"  {gf:6.2f} | {r0:7.4f} | {r20:7.4f} | {obf['r']:7.4f} | {obf['tilt_ratio']:9.5f} | {nrm:11.6f} | {w_mean:+9.5f} | {kind:<8} | {amp_r:9.2e}")

    # ==================================================================
    # [EXP-2] 外部空間伝播 vs 内部時計の傾斜比 tan(θ) = ||U_ext|| / ||U_int||
    #         初期にサイト間位相差（s * 0.15 rad）を与えて純粋 Tri(T) 発展
    # ==================================================================
    log("\n" + "-" * 96)
    log("[EXP-2] 外部/内部ノルム傾斜比 tan(θ) = ||U_ext|| / ||U_int|| 掃引（初期サイト位相勾配 0.15 rad, τ=80）")
    log("-" * 96)
    H_tilted = apply_link_tilt_64(H, 0.15, mode="signed_diff")
    H6 = H_tilted.reshape(8, 8, 8, 8, 8, 8)
    U_int_base = np.zeros_like(H6)
    U_int_base[:, :, 0, :, :, :] = H6[:, :, 0, :, :, :]
    U_int_base = U_int_base.reshape(64, 64, 64)
    U_int_base /= np.linalg.norm(U_int_base)

    U_ext_base = H6.copy()
    U_ext_base[:, :, 0, :, :, :] = 0.0
    U_ext_base = U_ext_base.reshape(64, 64, 64)
    U_ext_base /= np.linalg.norm(U_ext_base)

    log(f"  {'tanθ(0)':>8} | {'tilt(1)':>8} | {'tilt(20)':>9} | {'tilt(80)':>9} | {'r(80)':>7} | {'||Tri||(80)':>11} | {'型(tilt)':<8} | {'amp(tilt)':>9}")
    for tan_th in [0.1, 0.25, 0.5, 0.75, 1.0, 1.5, 2.0, np.sqrt(7), 3.5, 5.0, 10.0]:
        th = np.arctan(tan_th)
        U = np.cos(th) * U_int_base + np.sin(th) * U_ext_base
        U /= np.linalg.norm(U)
        tilts = []
        nrm = 0.0
        t1 = t20 = 0.0
        for st in range(1, 81):
            U, nrm = step_tri(U)
            ob = kuramoto_observables(U)
            tilts.append(ob["tilt_ratio"])
            if st == 1:
                t1 = ob["tilt_ratio"]
            if st == 20:
                t20 = ob["tilt_ratio"]
        obf = kuramoto_observables(U)
        kind, _, amp_t = classify_series(tilts[40:])
        log(f"  {tan_th:8.4f} | {t1:8.4f} | {t20:9.5f} | {obf['tilt_ratio']:9.5f} | {obf['r']:7.4f} | {nrm:11.6f} | {kind:<8} | {amp_t:9.2e}")

    # ==================================================================
    # [EXP-3] 離散共変接続 Tri_γ(T)：毎ステップ外部リンクに U(1) 傾斜角 γ を適用
    #         （外部 1 歩ごとに内部位相が γ 傾く：D_μ = ∂_μ - i γ A_μ の離散版）
    # ==================================================================
    log("\n" + "-" * 96)
    log("[EXP-3] 離散共変接続 Tri_γ(T)（毎ステップ外部リンクに傾斜角 γ を課す, τ=120）")
    log("-" * 96)
    log(f"  {'γ/π':>6} | {'γ [rad]':>8} | {'r_mean':>7} | {'r_amp':>9} | {'tilt_m':>8} | {'||Tri||_m':>10} | {'ω_mean':>9} | {'型(nP)':<8} | {'型(r)':<8}")
    for gf in np.linspace(0.0, 0.50, 26):
        gamma = gf * np.pi
        U = H.copy()
        rs = []
        nrms = []
        tilts = []
        psis = []
        for st in range(1, 121):
            # 共変接続：空間リンクを γ 傾けてから三角形ループ積を取る
            Ut = apply_link_tilt_64(U, gamma, mode="signed_diff")
            U, nrm = step_tri(Ut)
            ob = kuramoto_observables(U)
            rs.append(ob["r"])
            nrms.append(nrm)
            tilts.append(ob["tilt_ratio"])
            psis.append(ob["psi"])
        kind_n, _, _ = classify_series(nrms[60:])
        kind_r, _, amp_r = classify_series(rs[60:])
        omegas = [wrap_angle(psis[i] - psis[i - 1]) for i in range(60, 120)]
        log(f"  {gf:6.3f} | {gamma:8.5f} | {np.mean(rs[60:]):7.4f} | {amp_r:9.2e} | "
            f"{np.mean(tilts[60:]):8.4f} | {np.mean(nrms[60:]):10.6f} | {np.mean(omegas):+9.5f} | {kind_n:<8} | {kind_r:<8}")

    # ==================================================================
    # [EXP-3b] 空間 3 軸 (C in {1,2,3}) のみに共変傾斜角 γ を課した場合（1+3+4 分割尊重）
    # ==================================================================
    log("\n" + "-" * 96)
    log("[EXP-3b] 3次元空間軸 (C∈{1,2,3}) 限定の共変接続 Tri_γ^(3D)(T) (τ=120)")
    log("-" * 96)
    log(f"  {'γ/π':>6} | {'γ [rad]':>8} | {'r_mean':>7} | {'r_amp':>9} | {'tilt_m':>8} | {'||Tri||_m':>10} | {'ω_mean':>9} | {'型(nP)':<8} | {'型(r)':<8}")
    for gf in np.linspace(0.0, 0.50, 26):
        gamma = gf * np.pi
        U = H.copy()
        rs = []
        nrms = []
        tilts = []
        psis = []
        for st in range(1, 121):
            Ut = apply_link_tilt_64(U, gamma, mode="spatial_C")
            U, nrm = step_tri(Ut)
            ob = kuramoto_observables(U)
            rs.append(ob["r"])
            nrms.append(nrm)
            tilts.append(ob["tilt_ratio"])
            psis.append(ob["psi"])
        kind_n, _, _ = classify_series(nrms[60:])
        kind_r, _, amp_r = classify_series(rs[60:])
        omegas = [wrap_angle(psis[i] - psis[i - 1]) for i in range(60, 120)]
        log(f"  {gf:6.3f} | {gamma:8.5f} | {np.mean(rs[60:]):7.4f} | {amp_r:9.2e} | "
            f"{np.mean(tilts[60:]):8.4f} | {np.mean(nrms[60:]):10.6f} | {np.mean(omegas):+9.5f} | {kind_n:<8} | {kind_r:<8}")

    log(f"\nDone in {time.time() - t0:.2f}s.")
    out_path = "results/tri_loop_part12_tilt_kuramoto_probe_v0.txt"
    with open(out_path, "w", encoding="utf-8") as f:
        f.write("\n".join(lines) + "\n")
    print(f"Saved {out_path}")


if __name__ == "__main__":
    run()
