#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Part III 根本検証 v2：時間分離・指数読み（ラピディティ φ = ln A、固有時計 Θ、結合距離 D = 1/|k|）
による 1 粒子慣性（等速直線運動）テスト。
無パラメータ純粋 Tri(T) (64D: H = O_8 ⊗ M_8, 乱数なし)。

検証する核心の問い（τ を時間とみなさず、状態から時間と空間を読み出す）：
  (1) 初期の非対称（ラピディティ候補 φ_0 = ln(A_1/A_0)）を 0.0, 0.1, 0.2, 0.3, 0.5 と連続に変えたとき、
      Tri 発展後の定常値 φ_∞ は連続値を保持できるか（＝任意の等速 v = tanh φ を保てるか）？
      それとも 0 へ減衰するか、単一の離散値へ潰れるか？
  (2) 背景時計 M_8 の累積位相 Θ_bg と粒子時計 Θ_pr の比（固有時間の遅れ）は φ に依存するか？
  (3) 方向 n = e_1 を与えたとき、e_2, e_3 へ曲がらず直進（方向保存）するか？
  (4) [K10] の関係 u = q_1^{-1} q_2 = exp(φ + iθ) から読む結合係数 k = -tanh(w/2) と
      距離 D = 1/|k| はどう振る舞うか？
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


def build_boosted_outer(O8, phi0, mode="axis_weight"):
    """
    時間軸 e_0 と空間軸 e_1 の間に初期ラピディティ候補 phi0 を入れる 2 通りの構成：
      - mode="axis_weight": C=0 軸に cosh(phi0), C=1 軸に sinh(phi0) (他 C=2..7 は 0) -> 1+1D 局在
      - mode="boost_all":   O_8 全体に C=0 を e^{+phi0}, C=1 を e^{-phi0} で重み付け（大域ブースト）
      - mode="hyperbolic":  O_8 の (e_0, e_1) 面を双曲回転 [[cosh, sinh], [sinh, cosh]]（左作用）
    """
    if mode == "axis_weight":
        A = np.zeros_like(O8)
        A[:, 0, :] = np.cosh(phi0) * O8[:, 0, :]
        A[:, 1, :] = np.sinh(phi0) * O8[:, 1, :]
        return A
    elif mode == "boost_all":
        A = O8.copy()
        A[:, 0, :] *= np.exp(phi0)
        A[:, 1, :] *= np.exp(-phi0)
        return A
    elif mode == "hyperbolic":
        B = np.eye(8, dtype=np.float64)
        B[0, 0] = np.cosh(phi0); B[0, 1] = np.sinh(phi0)
        B[1, 0] = np.sinh(phi0); B[1, 1] = np.cosh(phi0)
        return np.einsum("pA,pCB->ACB", B, O8)
    raise ValueError(mode)


def extract_clock_and_rapidity(U, O8):
    U6 = U.reshape(8, 8, 8, 8, 8, 8)  # (A, a, C, b, B, c)
    U_bg = U6[:, :, :, 0:2, :, :]
    U_pr = U6[:, :, :, 2:4, :, :]

    # 各軸 C=0..7 の粒子エネルギー・背景エネルギー
    E_C_pr = np.array([float(np.sum(U_pr[:, :, C, :, :, :] ** 2)) for C in range(8)])
    E_C_bg = np.array([float(np.sum(U_bg[:, :, C, :, :, :] ** 2)) for C in range(8)])
    E_pr = float(np.sum(E_C_pr))

    # ラピディティ候補 1: 粒子自身の C=1 vs C=0 の対数振幅比 φ_10 = 0.5 ln(E_pr(1)/E_pr(0))
    phi_10 = 0.5 * np.log(max(E_C_pr[1], 1e-300) / max(E_C_pr[0], 1e-300))
    # 速度候補 v_10 = sqrt(E_pr(1)/E_pr(0)) (cosh/sinh 比として読む場合)
    ratio_10 = np.sqrt(max(E_C_pr[1], 0.0) / max(E_C_pr[0], 1e-300))
    # 他空間軸 (C=2..7) への漏れ（直進性チェック）
    leak_27 = float(np.sum(E_C_pr[2:]) / max(E_pr, 1e-300))

    # 背景時計 θ_bg (A=0,C=0,B=0,b=0) と粒子時計 θ_pr (C=0, C=1)
    def get_th(blk):
        c0 = 0.5 * (blk[4, 4] + blk[5, 5])
        cJ = 0.5 * (blk[5, 4] - blk[4, 5])
        amp = float(np.hypot(c0, cJ))
        return float(np.arctan2(cJ, c0)), amp

    th_bg0, amp_bg0 = get_th(U6[0, :, 0, 0, 0, :])
    blk_pr_c0 = np.einsum("AB,AaBc->ac", O8[:, 0, :], U6[:, :, 0, 2, :, :])
    blk_pr_c1 = np.einsum("AB,AaBc->ac", O8[:, 1, :], U6[:, :, 1, 2, :, :])
    th_pr_c0, amp_pr_c0 = get_th(blk_pr_c0)
    th_pr_c1, amp_pr_c1 = get_th(blk_pr_c1)

    # [K10] の関係 u = q_1^{-1} q_2 = exp(φ + iθ) (q_1=背景時計, q_2=粒子C=0時計)
    phi_rel = float(np.log(max(amp_pr_c0, 1e-300) / max(amp_bg0, 1e-300)))
    dth_c0 = wrap(th_pr_c0 - th_bg0)
    w = phi_rel + 1j * dth_c0
    k_val = -np.tanh(0.5 * w)
    D_k = float(1.0 / max(abs(k_val), 1e-300))

    return {
        "E_pr": E_pr,
        "E_C_pr": E_C_pr,
        "E_C_bg": E_C_bg,
        "phi_10": phi_10,
        "ratio_10": ratio_10,
        "leak_27": leak_27,
        "th_bg0": th_bg0,
        "th_pr_c0": th_pr_c0,
        "th_pr_c1": th_pr_c1,
        "dth_c0": dth_c0,
        "phi_rel": phi_rel,
        "abs_k": float(abs(k_val)),
        "D_k": D_k,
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

    log("=" * 120)
    log("Part III 根本検証 v2：時間分離・連続速度（ラピディティ φ）・固有時計比・結合距離 D=1/|k| テスト")
    log("無パラメータ純粋 Tri(T) (64D, ε = 0.08, τ = 0..40, 乱数なし)")
    log("=" * 120)

    # まず真空 H の完全対称性チェック
    mH = extract_clock_and_rapidity(H, O8)
    log(f"\n[0] 真空 H（時間分離前）の外側 8 軸エネルギー E_C_bg:")
    log("    " + ", ".join(f"C={c}:{mH['E_C_bg'][c]:.6f}" for c in range(8)))

    # 3 通りの初期構成で φ_0 を連続スイープ
    phi_list = [0.0, 0.1, 0.2, 0.4, 0.7]

    for mode, desc in [
        ("axis_weight", "Mode 1: 1+1D 局在 (C=0: cosh φ0, C=1: sinh φ0, C=2..7: 0)"),
        ("boost_all",   "Mode 2: 大域 O_8 異方重み (C=0: e^{+φ0}, C=1: e^{-φ0})"),
        ("hyperbolic",  "Mode 3: (e_0, e_1) 双曲ブースト B(φ0) O_8"),
    ]:
        log(f"\n--- {desc} (δθ = 0.20, τ = 0 -> 40) ---")
        log(
            f"  {'φ_0':>5} | {'tanh(φ0)':>8} | {'ratio(0)':>8} -> {'ratio(40)':>9} | "
            f"{'φ_10(40)':>9} | {'leak27(40)':>10} | {'Δθ_c0(0→40)':>18} | {'D_k(0→40)':>18} | {'E_pr(40)':>9}"
        )
        for phi0 in phi_list:
            A_out = build_boosted_outer(O8, phi0, mode=mode)
            Pr = make_probe_from_outer(A_out, M8, phase_shift=0.20)
            U = (H + 0.08 * Pr) / np.linalg.norm(H + 0.08 * Pr)
            m0 = extract_clock_and_rapidity(U, O8)
            for _ in range(40):
                U, _ = step_tri(U)
            m40 = extract_clock_and_rapidity(U, O8)
            log(
                f"  {phi0:5.2f} | {np.tanh(phi0):8.5f} | {m0['ratio_10']:8.5f} -> {m40['ratio_10']:9.5f} | "
                f"{m40['phi_10']:+9.5f} | {m40['leak_27']:10.6f} | "
                f"{m0['dth_c0']:+7.4f}->{m40['dth_c0']:+7.4f} | "
                f"{m0['D_k']:7.4f}->{m40['D_k']:7.4f} | {m40['E_pr']:9.6f}"
            )

    # 追加: Mode 1 で τ = 0..40 の時系列詳細（φ_0 = 0.4）と固有時計の 1 ステップ進み角
    log("\n--- 詳細追跡: Mode 1 (φ_0 = 0.40, δθ = 0.20) の固有時計 Θ_bg vs Θ_pr (τ = 0..20) ---")
    log(f"  {'τ':>3} | {'th_bg0':>9} | {'th_pr_c0':>9} | {'th_pr_c1':>9} | {'dth_c0':>9} | {'ratio_10':>9} | {'leak27':>9}")
    A_out = build_boosted_outer(O8, 0.40, mode="axis_weight")
    Pr = make_probe_from_outer(A_out, M8, phase_shift=0.20)
    U = (H + 0.08 * Pr) / np.linalg.norm(H + 0.08 * Pr)
    for st in range(0, 21):
        if st in (0, 1, 2, 3, 4, 5, 6, 10, 15, 20):
            m = extract_clock_and_rapidity(U, O8)
            log(
                f"  {st:3d} | {m['th_bg0']:+9.5f} | {m['th_pr_c0']:+9.5f} | {m['th_pr_c1']:+9.5f} | "
                f"{m['dth_c0']:+9.5f} | {m['ratio_10']:9.5f} | {m['leak_27']:9.6f}"
            )
        if st < 20:
            U, _ = step_tri(U)

    log(f"\nDone in {time.time() - t0:.2f}s.")
    out_path = "results/tri_loop_xyzt_rapidity_and_clock_test_v2.txt"
    with open(out_path, "w", encoding="utf-8") as f:
        f.write("\n".join(lines) + "\n")
    print(f"Saved {out_path}")


if __name__ == "__main__":
    run()
