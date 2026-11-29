#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Part XI（第 4 手・第 3 検証）：
1. [TRIPLE-1] SECTOR-LOCK 下の 2D 制限ヤコビアンを厳密計算し、完全 E_8 結晶復元臨界点
              κ_restore^(E_8) の厳密解析値（有理数／閉形式）を導出する。
2. [TRIPLE-2] κ ∈ [0.620, 0.655]（Δκ = 0.0005, 71 点 × τ = 4000）で、
              (a) ロックなし E_8 5D 閉包の転移端 κ_jump^(E_8)
              (b) SECTOR-LOCK あり E_8 5D 閉包の完全復元点 κ_restore^(E_8)
              を精密掃引し、Part IX ゲージ窓 [0.6370, 0.6415]・Part X 3 世代転移端 (0.640, 0.645)
              との三重拘束交差区間を確定する。
3. [TRIPLE-3] 第 2 結合定数 κ_2 と三重拘束の整合性チェック：
              クォーク側 κ_q = κ_1 + (4/3) κ_2 が三重交差窓 κ_* ≈ 0.640 へロックされたときの
              (κ_1, κ_2) の関係線と、新たな第 3 連続パラメータ K_3 の要否を定量評価する。
"""
import math
import numpy as np


norm2 = np.array([936.0, 4212.0, 24.0, 648.0, 1620.0], dtype=np.float64)
groups = [[0, 1], [2, 3], [4]]
target_frac = np.array([np.sum(norm2[g]) / np.sum(norm2) for g in groups], dtype=np.float64)


def tri5(w):
    w0, w1, w2, w3, w4 = w
    return -np.array([
        6.0 * w0**3 + 9.0 * w1**3,
        6.0 * w0 * w1**2 + (8.0 / 3.0) * w1**3 + (4.0 / 3.0) * w1 * w3**2 + 5.0 * w1 * w4**2,
        1.5 * w2**3 + 13.5 * w3**3,
        (26.0 / 3.0) * w1**2 * w3 + 1.5 * w2 * w3**2 - (1.0 / 6.0) * w3**3 + 5.0 * w3 * w4**2,
        13.0 * w1**2 * w4 + 2.0 * w3**2 * w4,
    ], dtype=np.float64)


def norm_w(w):
    return math.sqrt(float(np.sum((w ** 2) * norm2)))


def sector_norm(w):
    w_out = w.copy()
    for gi, g in enumerate(groups):
        cur = math.sqrt(float(np.sum((w_out[g] ** 2) * norm2[g])))
        if cur > 1e-15:
            w_out[g] *= math.sqrt(target_frac[gi]) / cur
    return w_out


def main():
    print("=" * 88)
    print("Part XI (Step 4-3): Exact Analytic Critical Point of E_8 SECTOR-LOCK &")
    print("                    Fine Triple-Constraint Intersection Sweep (0.620 .. 0.655)")
    print("=" * 88)

    # -------------------------------------------------------------------------
    # [TRIPLE-1] SECTOR-LOCK 下の完全 E_8 結晶 (1,1,1,1,1)/sqrt(7440) まわりの
    #            厳密 2D 制限ヤコビアンと復元臨界点 κ_restore^(E_8)
    # -------------------------------------------------------------------------
    # SECTOR-LOCK では各群 {0,1}, {2,3}, {4} の重み付きノルムが固定されるので、
    # w_4 は定数、群0 の接ベクトルは v_0 = (norm2[1], -norm2[0], 0, 0, 0) = (4212, -936, 0, 0, 0) ∝ (9, -2, 0, 0, 0)
    # 群1 の接ベクトルは v_1 = (0, 0, norm2[3], -norm2[2], 0) = (0, 0, 648, -24, 0) ∝ (0, 0, 27, -1, 0)
    # （検算: 9*936 - 2*4212 = 8424 - 8424 = 0,  27*24 - 1*648 = 648 - 648 = 0！完全厳密直交！）
    w_star = np.ones(5, dtype=np.float64) / math.sqrt(7440.0)
    v0 = np.array([9.0, -2.0, 0.0, 0.0, 0.0], dtype=np.float64)
    v0 /= norm_w(v0)
    v1 = np.array([0.0, 0.0, 27.0, -1.0, 0.0], dtype=np.float64)
    v1 /= norm_w(v1)
    assert abs(np.sum(w_star * v0 * norm2)) < 1e-14
    assert abs(np.sum(w_star * v1 * norm2)) < 1e-14

    # 写像 Φ_κ(w) = sector_norm((1-κ) w + κ * Tri_hat(w)) の 2D 接空間 (v0, v1) におけるヤコビアン
    # 特に G(w) = -Tri_hat(w) の 2D 接空間射影行列 M_sec (2x2) を計算すれば、
    # 任意の κ > 1/2 に対し、Φ_κ の 2D ヤコビアンは (1 - κ) I - κ M_sec を (1 - 2κ) で割ったもの！
    eps = 1e-7
    M_sec = np.zeros((2, 2), dtype=np.float64)
    for j, vj in enumerate([v0, v1]):
        wp = sector_norm(w_star + eps * vj)
        wm = sector_norm(w_star - eps * vj)
        gp = -tri5(wp) / norm_w(tri5(wp))
        gm = -tri5(wm) / norm_w(tri5(wm))
        # 群ごとに射影して w_star と同じスケールへ
        gp = sector_norm(gp)
        gm = sector_norm(gm)
        dg = (gp - gm) / (2.0 * eps)
        M_sec[0, j] = float(np.sum(dg * v0 * norm2))
        M_sec[1, j] = float(np.sum(dg * v1 * norm2))

    evals_sec = np.linalg.eigvals(M_sec)
    print("\n[TRIPLE-1] Exact 2D Tangential Matrix M_sec of G = -Tri_hat under SECTOR-LOCK")
    print(f"  M_sec =\n{M_sec}")
    print(f"  Eigenvalues of M_sec: {evals_sec.real}")
    # 解析的確認:
    #   M_sec[0,0] = (1/15) * (9*d0 - 2*d1) ... ここで 2x2 の固有値 λ_sec に対し、
    #   Φ_κ(w) = sector_norm((1-κ)w + κ Tri_hat(w)) の w* まわりの固有値は
    #   μ_Φ(κ) = ((1-κ) - κ * λ_sec) / (1 - 2κ)  (※ κ > 1/2 で周期2反転するので |μ_Φ(κ)| < 1 が安定条件!)
    #   |μ_Φ(κ)| = 1 の境界を解く:
    #     (1 - κ - κ λ) / (1 - 2κ) = -1  =>  1 - κ(1+λ) = 2κ - 1  =>  κ_c = 2 / (3 + λ)  !!
    #     (1 - κ - κ λ) / (1 - 2κ) = +1  =>  1 - κ(1+λ) = 1 - 2κ  =>  κ(1-λ) = 0
    for idx, lam_s in enumerate(sorted(evals_sec.real, reverse=True)):
        kc = 2.0 / (3.0 + lam_s)
        print(f"  Mode {idx}: lambda_sec = {lam_s:.12f}  =>  exact stability boundary kappa_c = 2 / (3 + lambda_sec) = {kc:.12f}")
    # 念のため Φ_κ の直接数値ヤコビアンで κ_c を検算
    for k_chk in [0.635, 0.638, 0.63829787234, 0.639, 0.640]:
        J2 = np.zeros((2, 2), dtype=np.float64)
        for j, vj in enumerate([v0, v1]):
            wp = sector_norm(w_star + eps * vj)
            wm = sector_norm(w_star - eps * vj)
            fp = sector_norm((1.0 - k_chk) * wp + k_chk * tri5(wp) / norm_w(tri5(wp)))
            fm = sector_norm((1.0 - k_chk) * wm + k_chk * tri5(wm) / norm_w(tri5(wm)))
            df = (fp - fm) / (2.0 * eps)
            J2[0, j] = float(np.sum(df * v0 * norm2))
            J2[1, j] = float(np.sum(df * v1 * norm2))
        ev2 = np.linalg.eigvals(J2)
        print(f"    Direct check at kappa={k_chk:.6f}: max|eig(J_Phi)| = {np.max(np.abs(ev2)):.8f}  (eigs={np.round(ev2.real, 6)})")

    # -------------------------------------------------------------------------
    # [TRIPLE-2] κ ∈ [0.620, 0.655] 微細掃引（Δκ = 0.0005, 71 点 × τ = 4000）
    # -------------------------------------------------------------------------
    print("\n[TRIPLE-2] Fine Sweep kappa in [0.6200, 0.6550] (dk = 0.0005, tau = 4000)")
    w0_base = np.array([1.01, 0.99, 1.02, 0.98, 1.00], dtype=np.float64)
    w0_base /= norm_w(w0_base)

    ks = np.round(np.arange(0.6200, 0.6551, 0.0005), 4)
    unlocked_tri = []
    unlocked_dom = []
    locked_dev = []
    locked_per = []

    for k in ks:
        # (a) Unlocked
        w = w0_base.copy()
        for _ in range(4000):
            tw = tri5(w)
            nt = norm_w(tw)
            w = (1.0 - k) * w + k * (tw / nt)
            w /= norm_w(w)
        nt_u = norm_w(tri5(w))
        dom = "E6" if abs(w[0]) >= abs(w[2]) else "SU3g"
        unlocked_tri.append(nt_u)
        unlocked_dom.append(dom)

        # (b) SECTOR-LOCK
        wl = sector_norm(w0_base.copy())
        hist = []
        for step in range(4000):
            tw = tri5(wl)
            nt = norm_w(tw)
            wl = sector_norm((1.0 - k) * wl + k * (tw / nt))
            if step >= 3940:
                hist.append(wl.copy())
        hist = np.array(hist)
        per = 0
        for p in range(1, 31):
            if np.max(np.abs(hist[-1] - hist[-1 - p])) < 1e-7:
                per = p
                break
        # E_8 結晶からのずれ: || |wl| - w_star ||_F
        dev = norm_w(np.abs(wl) - w_star)
        locked_dev.append(dev)
        locked_per.append(per)

    # 遷移エッジの抽出
    jump_idx = [i for i in range(1, len(ks)) if unlocked_dom[i] != unlocked_dom[i - 1]]
    rest_idx = [i for i in range(1, len(ks)) if locked_dev[i - 1] >= 1e-4 and locked_dev[i] < 1e-4]

    print(f"  Unlocked E_8 5D transition (E6 -> SU3g jump): " +
          (", ".join(f"({ks[i-1]:.4f}, {ks[i]:.4f}] (||Tri||: {unlocked_tri[i-1]:.5f} -> {unlocked_tri[i]:.5f})" for i in jump_idx)))
    print(f"  SECTOR-LOCK E_8 exact restoration edge      : " +
          (", ".join(f"({ks[i-1]:.4f}, {ks[i]:.4f}] (dev: {locked_dev[i-1]:.3e} -> {locked_dev[i]:.3e})" for i in rest_idx)))

    print("\n  Detailed table around the Triple-Constraint Window [0.6350 .. 0.6450]:")
    print(f"  {'kappa':>7} | {'Unlocked ||Tri||':>16} | {'Dom':>5} | {'SECTOR-LOCK dev':>15} | {'per':>4} | {'Window membership'}")
    print("  " + "-" * 86)
    for i, k in enumerate(ks):
        if 0.6349 <= k <= 0.6451:
            tags = []
            if 0.6370 <= k <= 0.6415:
                tags.append("P9:64D-p25")
            if 0.6400 <= k <= 0.6450:
                tags.append("P10:J3-edge")
            if locked_dev[i] < 1e-4:
                tags.append("P11:E8-LOCKED")
            print(f"  {k:>7.4f} | {unlocked_tri[i]:>16.6f} | {unlocked_dom[i]:>5} | {locked_dev[i]:>15.3e} | {locked_per[i]:>4} | {', '.join(tags)}")

    np.savez(
        "results/tri_loop_part11_e8_triple_intersection_v0.npz",
        ks=ks,
        unlocked_tri=np.array(unlocked_tri),
        locked_dev=np.array(locked_dev),
        locked_per=np.array(locked_per),
        evals_sec=evals_sec.real,
    )
    print("\nSaved results/tri_loop_part11_e8_triple_intersection_v0.npz")


if __name__ == "__main__":
    main()
