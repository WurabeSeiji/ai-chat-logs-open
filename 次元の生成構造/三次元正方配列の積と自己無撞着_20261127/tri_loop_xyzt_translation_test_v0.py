#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Part III 根本検証：1 粒子の並進動力学テスト（読み方 X [サイト位置] vs 読み方 Y [位相・関係]）
無パラメータ純粋 Tri(T) (64D: H = O_8 ⊗ M_8, κ = 1.0, 乱数なし)。

目的：
  理屈ではなく実際の動力学で、1 つの粒子を Tri(T) で発展させたときに
  「静止は静止に、並進（方向と速度を与えた状態）は等速直進の並進になるか」を
  読み方 X（8 サイト空間座標）と読み方 Y（背景 H との相対位相 Δθ・虚軸方向 n・ln A）の
  双方で直接計測して判定する。
"""
import os
import time
import numpy as np
from bm_product_algebra_tables_v0 import make_mult_table
from tri_loop_large_crystal_v0 import tri_prod_fast, tensor_prod_3d
from tri_loop_part6_scattering_chsh_v0 import build_H_and_M8, step_tri


def wrap(x):
    return float((x + np.pi) % (2.0 * np.pi) - np.pi)


def make_probe_from_outer(A_out, M8, phase_shift=0.0):
    """外側 8x8x8 テンソル A_out と、位相 phase_shift だけ回した内側 M8 (b in {2,3}) から 64D プローブを構成"""
    c, s = np.cos(phase_shift), np.sin(phase_shift)
    R = np.eye(8, dtype=np.float64)
    R[4, 4] = c; R[4, 5] = -s
    R[5, 4] = s; R[5, 5] = c
    M_rot = np.einsum("pa,abc->pbc", R, M8)
    P_in = np.zeros((8, 8, 8), dtype=np.float64)
    P_in[:, 2:4, :] = M_rot[:, 0:2, :]
    P = tensor_prod_3d(A_out, P_in)
    n = float(np.linalg.norm(P))
    return P / n if n > 1e-15 else P


def measure_xyzt(U, O8):
    """
    状態 U (64,64,64) から、読み方 X（サイト重心）と読み方 Y（相対位相・虚軸方向・ln A）を同時抽出。
    """
    U6 = U.reshape(8, 8, 8, 8, 8, 8)  # (A, a, C, b, B, c)
    # 粒子チャネル b in {2, 3}、背景チャネル b in {0, 1}
    U_pr = U6[:, :, :, 2:4, :, :]
    U_bg = U6[:, :, :, 0:2, :, :]

    # --- 読み方 X: サイト A=0..7 のエネルギー重み w_A と 3 ビット座標 r_A in {0,1}^3 ---
    E_site_pr = np.array([float(np.sum(U_pr[A] ** 2)) for A in range(8)])
    E_pr_tot = float(np.sum(E_site_pr))
    coords = np.array([[(A >> 0) & 1, (A >> 1) & 1, (A >> 2) & 1] for A in range(8)], dtype=np.float64)
    if E_pr_tot > 1e-30:
        w_site = E_site_pr / E_pr_tot
        x_com = coords.T @ w_site  # (3,)
        site_peak = int(np.argmax(E_site_pr))
        site_peak_frac = float(E_site_pr[site_peak] / E_pr_tot)
    else:
        x_com = np.zeros(3)
        site_peak = -1
        site_peak_frac = 0.0

    # --- 読み方 Y: 背景時計位相 θ_bg vs 粒子位相 θ_pr、および外側 C=0..7 軸別エネルギー ---
    # 背景時計 (A=0, C=0, B=0, b=0, {4,5})
    blk_bg = U6[0, :, 0, 0, 0, :]
    th_bg = float(np.arctan2(0.5 * (blk_bg[5, 4] - blk_bg[4, 5]), 0.5 * (blk_bg[4, 4] + blk_bg[5, 5])))
    # 粒子時計 (全 (A,C,B) について背景 O8 で重み付け射影した内側 {4,5} 2x2 ブロック)
    blk_pr_proj = np.einsum("ACB,AaCBc->ac", O8, U6[:, :, :, 2, :, :])
    c0_p = 0.5 * (blk_pr_proj[4, 4] + blk_pr_proj[5, 5])
    cJ_p = 0.5 * (blk_pr_proj[5, 4] - blk_pr_proj[4, 5])
    th_pr_o8 = float(np.arctan2(cJ_p, c0_p))
    # 局所 (0,0,0) 粒子時計
    blk_pr0 = U6[0, :, 0, 2, 0, :]
    th_pr0 = float(np.arctan2(0.5 * (blk_pr0[5, 4] - blk_pr0[4, 5]), 0.5 * (blk_pr0[4, 4] + blk_pr0[5, 5])))

    # 外側 C=0..7 (基底軸 e_0..e_7) 上の粒子エネルギー分布
    E_C_pr = np.array([float(np.sum(U_pr[:, :, C, :, :, :] ** 2)) for C in range(8)])
    # 反対称流束（運動量候補）：A < B vs A > B の粒子エネルギー非対称、および e_1 方向 L_1 射影
    # L_1: O_8[1, :, :] 方向の内積
    O8_L1 = np.einsum("pA,pCB->ACB", O8[1], O8)  # 1 方向シフト
    # 粒子テンソルの C=1,2,3 軸への符号付き射影（背景との内積）
    # 背景 U_bg (b=0) と 粒子 U_pr (b=2) の各 C=0..7 スライス内積 <U_bg(C), U_pr(C)>
    cross_C = np.array([
        float(np.sum(U6[:, :, C, 0, :, :] * U6[:, :, C, 2, :, :]))
        for C in range(8)
    ])
    # ローレンツ符号候補: E_C(0) - sum_{m=1..7} E_C(m)
    lor_bg = float(np.sum(U_bg[:, :, 0, :, :, :] ** 2) - np.sum(U_bg[:, :, 1:, :, :, :] ** 2))
    lor_pr = float(E_C_pr[0] - np.sum(E_C_pr[1:]))

    return {
        "E_pr": E_pr_tot,
        "x_com": x_com,
        "site_peak": site_peak,
        "site_peak_frac": site_peak_frac,
        "th_bg": th_bg,
        "th_pr_o8": th_pr_o8,
        "th_pr0": th_pr0,
        "dth_o8": wrap(th_pr_o8 - th_bg),
        "dth_0": wrap(th_pr0 - th_bg),
        "E_C_pr": E_C_pr,
        "cross_C": cross_C,
        "lor_pr": lor_pr,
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

    # 各種初期 1 粒子プローブ（外側 8x8x8）
    D0 = np.zeros((8, 8, 8)); D0[0, 0, 0] = 1.0

    # [Case 1] 静止粒子候補: δ_000 (サイト 0 局在)
    P_rest = make_probe_from_outer(D0, M8, phase_shift=0.0)

    # [Case 2] サイト 0→1 並進候補 (読み方 X): δ_000 に 0->1 反対称リンク (運動量流束) を加える
    A_hop = D0.copy()
    A_hop[0, 1, 1] += 0.3
    A_hop[1, 1, 0] -= 0.3
    P_hop = make_probe_from_outer(A_hop, M8, phase_shift=0.0)

    # [Case 3] 波束・運動量候補 (読み方 X): サイト A=0..7 に e_1 方向 (bit0) の位相勾配を乗せた波束
    # O_8 の各サイト A に bit0(A) で位相を変える (0 -> 0, 1 -> +0.4 rad)
    P_wave_x = np.zeros((64, 64, 64), dtype=np.float64)
    for A in range(8):
        bit0 = A & 1
        ph = 0.4 * bit0
        c, s = np.cos(ph), np.sin(ph)
        R = np.eye(8); R[4, 4] = c; R[4, 5] = -s; R[5, 4] = s; R[5, 5] = c
        Mr = np.einsum("pa,abc->pbc", R, M8)
        for C in range(8):
            for B in range(8):
                if abs(O8[A, C, B]) > 0.5:
                    P_wave_x[A*8:(A+1)*8, C*8+2:C*8+4, B*8:(B+1)*8] = O8[A, C, B] * Mr[:, 0:2, :]
    P_wave_x /= np.linalg.norm(P_wave_x)

    # [Case 4] 背景 H との相対位相差 δθ を持つ粒子 (読み方 Y: 静止 vs 相対位相 δθ=0.3 rad)
    P_phase_o8 = make_probe_from_outer(O8, M8, phase_shift=0.30)
    P_phase_d0 = make_probe_from_outer(D0, M8, phase_shift=0.30)

    # [Case 5] 外側 O_8 の e_1 方向にブースト/回転生成子 L_1 を乗せた粒子 (読み方 Y: 方向 n=e_1)
    # L_1 = O_8[1, :, :] を左から掛けた O_8 (つまり e_1 方向の運動量モード)
    A_dir1 = np.einsum("pA,pCB->ACB", O8[1], O8)
    P_dir1 = make_probe_from_outer(O8 + 0.3 * A_dir1, M8, phase_shift=0.20)

    cases = [
        ("Case 1: 静止 δ_000 (δθ=0)", P_rest),
        ("Case 2: 0→1 流束付き δ_000+hop", P_hop),
        ("Case 3: サイト位相勾配波束 (bit0)", P_wave_x),
        ("Case 4a: 大域 O_8 + 相対位相 δθ=0.30", P_phase_o8),
        ("Case 4b: 局在 δ_000 + 相対位相 δθ=0.30", P_phase_d0),
        ("Case 5: 方向 n=e_1 (O_8+0.3 L_1) + δθ=0.20", P_dir1),
    ]

    log("=" * 116)
    log("Part III 根本検証：1 粒子の並進動力学テスト（読み方 X [サイト重心] vs 読み方 Y [相対位相・方向]）")
    log("無パラメータ純粋 Tri(T), ε = 0.08, τ = 0..40, 乱数なし")
    log("=" * 116)

    for title, Pr in cases:
        log(f"\n--- {title} ---")
        log(f"  {'τ':>3} | {'E_pr':>9} | {'X:重心 (x,y,z)':<22} | {'peak(frac)':<11} | {'Y:Δθ(O8)':>9} | {'Y:Δθ(0)':>9} | {'Y:E_C(0)/E_pr':>13} | {'Y:cross(0,1,2,3)'}")
        U = (H + 0.08 * Pr) / np.linalg.norm(H + 0.08 * Pr)
        for st in range(0, 41):
            if st in (0, 1, 2, 3, 5, 10, 15, 20, 30, 40):
                m = measure_xyzt(U, O8)
                xc = f"({m['x_com'][0]:.3f},{m['x_com'][1]:.3f},{m['x_com'][2]:.3f})"
                pk = f"A={m['site_peak']}({m['site_peak_frac']:.2f})"
                ec0 = m["E_C_pr"][0] / max(m["E_pr"], 1e-30)
                cr = m["cross_C"]
                cr_s = f"[{cr[0]:+.2e},{cr[1]:+.2e},{cr[2]:+.2e},{cr[3]:+.2e}]"
                log(f"  {st:3d} | {m['E_pr']:9.6f} | {xc:<22} | {pk:<11} | {m['dth_o8']:+9.5f} | {m['dth_0']:+9.5f} | {ec0:13.5f} | {cr_s}")
            if st < 40:
                U, _ = step_tri(U)

    log(f"\nDone in {time.time() - t0:.2f}s.")
    out_path = "results/tri_loop_xyzt_translation_test_v0.txt"
    with open(out_path, "w", encoding="utf-8") as f:
        f.write("\n".join(lines) + "\n")
    print(f"Saved {out_path}")


if __name__ == "__main__":
    run()
