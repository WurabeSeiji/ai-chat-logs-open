#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Part III 根本検証 v1：指数読み O = exp(ln A + n*θ) における「等速並進」の可否テスト
無パラメータ純粋 Tri(T) (64D: H = O_8 ⊗ M_8, ε = 0.08, τ = 0..120, 乱数なし)。

目的：
  「指数読み（実指数 ln A 側・虚指数 n*θ 側）のもとで、Tri(T) の反復が
   本当に等速直線運動（x(τ) = x_0 + v*τ）を生むのか、
   それとも停止・減衰（λ^τ → ln A は線形だがエネルギー消滅）・3^τ 発散／崩壊になるのか」
  を τ = 0..120 の長期追跡で白黒つける。
"""
import os
import time
import numpy as np
from bm_product_algebra_tables_v0 import make_mult_table
from tri_loop_large_crystal_v0 import tensor_prod_3d
from tri_loop_part6_scattering_chsh_v0 import build_H_and_M8, step_tri


def wrap(x):
    return float((x + np.pi) % (2.0 * np.pi) - np.pi)


def make_probe_from_outer(A_out, M8, phase_shift=0.0):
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


def measure_exp(U, O8):
    """
    指数読み O = exp(ln A + n*θ) の両成分（実指数 ln A 側、虚指数 θ 側）を同時計測。
    """
    U6 = U.reshape(8, 8, 8, 8, 8, 8)  # (A, a, C, b, B, c)
    U_pr = U6[:, :, :, 2:4, :, :]
    U_bg = U6[:, :, :, 0:2, :, :]

    E_pr = float(np.sum(U_pr ** 2))
    E_bg = float(np.sum(U_bg ** 2))
    ln_Epr = 0.5 * np.log(max(E_pr, 1e-300))

    # 外側 C=0..7 軸の粒子エネルギーと対数比 ln(A_1 / A_0) = 0.5 ln(E_C(1)/E_C(0))
    E_C = np.array([float(np.sum(U_pr[:, :, C, :, :, :] ** 2)) for C in range(8)])
    ln_r10 = 0.5 * np.log(max(E_C[1], 1e-300) / max(E_C[0], 1e-300))

    # サイト A=0,1 の粒子エネルギー対数比 D_log(0->1) = -0.5 ln(E_site(1)/E_site(0))
    E_s0 = float(np.sum(U_pr[0] ** 2))
    E_s1 = float(np.sum(U_pr[1] ** 2))
    dlog_01 = -0.5 * np.log(max(E_s1, 1e-300) / max(E_s0, 1e-300))

    # 背景時計位相 θ_bg と粒子位相 θ_pr (O8 射影 / 局所 000 / C=1 軸)
    blk_bg = U6[0, :, 0, 0, 0, :]
    th_bg = float(np.arctan2(0.5 * (blk_bg[5, 4] - blk_bg[4, 5]), 0.5 * (blk_bg[4, 4] + blk_bg[5, 5])))

    blk_pr_o8 = np.einsum("ACB,AaCBc->ac", O8, U6[:, :, :, 2, :, :])
    th_pr_o8 = float(np.arctan2(0.5 * (blk_pr_o8[5, 4] - blk_pr_o8[4, 5]), 0.5 * (blk_pr_o8[4, 4] + blk_pr_o8[5, 5])))

    blk_pr0 = U6[0, :, 0, 2, 0, :]
    th_pr0 = float(np.arctan2(0.5 * (blk_pr0[5, 4] - blk_pr0[4, 5]), 0.5 * (blk_pr0[4, 4] + blk_pr0[5, 5])))

    # 背景側の歪み（Part III 式 (3) 相当：背景 b={0,1} の E(0,0) vs E(1,0)）
    E_bg_00 = float(np.sum(U_bg[0, :, 0, :, 0, :] ** 2))
    E_bg_10 = float(np.sum(U_bg[1, :, 1, :, 0, :] ** 2))
    dlog_bg = -0.5 * np.log(max(E_bg_10, 1e-300) / max(E_bg_00, 1e-300))

    return {
        "E_pr": E_pr,
        "ln_A_pr": ln_Epr,
        "ln_r10": ln_r10,
        "dlog_01": dlog_01,
        "dlog_bg": dlog_bg,
        "dth_o8": wrap(th_pr_o8 - th_bg),
        "dth_0": wrap(th_pr0 - th_bg),
        "E_C0_frac": E_C[0] / max(E_pr, 1e-300),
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
    D0 = np.zeros((8, 8, 8)); D0[0, 0, 0] = 1.0

    # Case A: 背景と同じチャネル b={0,1} への対称伸縮（第 3 速報 λ=1/3 減衰モード対照）
    # e_1 方向のみ +0.05 伸長した背景歪み
    S_stretch = O8.copy()
    S_stretch[:, 1, :] *= 1.05
    H_stretch = tensor_prod_3d(S_stretch, M8)
    H_stretch /= np.linalg.norm(H_stretch)

    # Case B: v0 の Case 4b（局在 δ_000 + δθ=0.30）を τ=120 まで延長
    P_4b = make_probe_from_outer(D0, M8, phase_shift=0.30)

    # Case C: v0 の Case 5（O_8 + 0.3 L_1 + δθ=0.20）を τ=120 まで延長
    A_dir1 = np.einsum("pA,pCB->ACB", O8[1], O8)
    P_5 = make_probe_from_outer(O8 + 0.3 * A_dir1, M8, phase_shift=0.20)

    # Case D: 純粋回転 L_1 のみ（O_8 に対する SO(3) 回転生成子、δθ=0.20）
    # 外側 {1,2,3} の 2-3 面回転（L_1 反対称生成子）を O_8 に作用
    G23 = np.zeros((8, 8)); G23[2, 3] = -1.0; G23[3, 2] = 1.0
    A_rot = (
        np.einsum("pA,pCB->ACB", G23, O8)
        + np.einsum("pC,ApB->ACB", G23, O8)
        + np.einsum("pB,ACp->ACB", G23, O8)
    )
    P_rot = make_probe_from_outer(O8 + 0.3 * A_rot, M8, phase_shift=0.20)

    log("=" * 124)
    log("Part III 根本検証 v1：指数読み O = exp(ln A + n*θ) における「等速並進」の長期検証（τ = 0..120）")
    log("無パラメータ純粋 Tri(T), 64D, 乱数なし")
    log("=" * 124)

    # --- Case A: 背景チャネル伸縮モード (ln A の等速直線 = 減衰の確認) ---
    log("\n--- Case A: 背景チャネル e_1 伸縮歪み (第 3 速報 λ=1/3 モード対照) ---")
    log(f"  {'τ':>3} | {'Δln(A_bg,1/A_bg,0)':>20} | {'比 Δ(τ)/Δ(τ-1)':>16} | {'ln|Δln| (線形なら等比減衰)':>26}")
    U = H_stretch.copy()
    prev_d = None
    for st in range(0, 16):
        U6 = U.reshape(8, 8, 8, 8, 8, 8)
        e0 = float(np.sum(U6[:, :, 0, 0:2, :, :] ** 2))
        e1 = float(np.sum(U6[:, :, 1, 0:2, :, :] ** 2))
        d = 0.5 * np.log(e1 / e0)
        ratio_s = f"{d / prev_d:16.8f}" if (prev_d is not None and abs(prev_d) > 1e-15) else f"{'-':>16}"
        ln_d = np.log(abs(d)) if abs(d) > 1e-300 else -999.0
        log(f"  {st:3d} | {d:+20.12e} | {ratio_s} | {ln_d:+26.8f}")
        prev_d = d
        if st < 15:
            U, _ = step_tri(U)

    # --- Case B, C, D: 粒子プローブ (τ = 0..120、偶数ステップで速度計測) ---
    probe_cases = [
        ("Case B (=v0 Case 4b): 局在 δ_000 + δθ=0.30", P_4b),
        ("Case C (=v0 Case 5):  O_8 + 0.3 L_1 + δθ=0.20", P_5),
        ("Case D (純回転モード): O_8 + 0.3 G23(SO3) + δθ=0.20", P_rot),
    ]

    sample_steps = [0, 2, 4, 6, 10, 20, 30, 40, 50, 60, 80, 100, 120]

    for title, Pr in probe_cases:
        log(f"\n--- {title} ---")
        log(
            f"  {'τ':>3} | {'ln A_pr':>10} | {'v(lnA)/2st':>11} | {'ln(A1/A0)':>10} | "
            f"{'D_log(0→1)':>10} | {'Δθ(O8) unwrap':>14} | {'v_θ / 10st':>12} | {'Δθ(0)':>9}"
        )
        U = (H + 0.08 * Pr) / np.linalg.norm(H + 0.08 * Pr)
        prev_th = None
        th_unwrap = 0.0
        hist = {}
        for st in range(0, 121):
            if st % 2 == 0:
                m = measure_exp(U, O8)
                if prev_th is None:
                    th_unwrap = m["dth_o8"]
                else:
                    th_unwrap += wrap(m["dth_o8"] - prev_th)
                prev_th = m["dth_o8"]
                hist[st] = (m, th_unwrap)
                if st in sample_steps:
                    v_lnA = (m["ln_A_pr"] - hist[st - 2][0]["ln_A_pr"]) if (st >= 2 and (st - 2) in hist) else 0.0
                    v_th10 = (th_unwrap - hist[st - 10][1]) if (st >= 10 and (st - 10) in hist) else float("nan")
                    v_th_s = f"{v_th10:+12.6f}" if not np.isnan(v_th10) else f"{'-':>12}"
                    log(
                        f"  {st:3d} | {m['ln_A_pr']:+10.6f} | {v_lnA:+11.2e} | {m['ln_r10']:+10.5f} | "
                        f"{m['dlog_01']:+10.5f} | {th_unwrap:+14.6f} | {v_th_s} | {m['dth_0']:+9.5f}"
                    )
            if st < 120:
                U, _ = step_tri(U)

    log(f"\nDone in {time.time() - t0:.2f}s.")
    out_path = "results/tri_loop_xyzt_exp_velocity_test_v1.txt"
    with open(out_path, "w", encoding="utf-8") as f:
        f.write("\n".join(lines) + "\n")
    print(f"Saved {out_path}")


if __name__ == "__main__":
    run()
