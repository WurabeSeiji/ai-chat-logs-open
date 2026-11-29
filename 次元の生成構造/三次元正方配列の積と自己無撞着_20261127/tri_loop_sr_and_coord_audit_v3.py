#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Part III・第 1 論文 根本検証 v3（ルート A × ルート B 両面検証）
10/23 論文 [K10]（note n5a455168899b）の正しい座標系・特殊相対性理論の要件が、
現行の Tri(T)（ルート A: H = O_8 ⊗ M_8）で成立するか、
それとも第 1 論文の前提（ルート B: M_8 複素面ロック vs 元の O_8 結晶）からやり直しが必要かを
数値で白黒つける（乱数なし・機械精度）。
"""
import os
import time
import numpy as np
from bm_product_algebra_tables_v0 import make_mult_table
from tri_loop_large_crystal_v0 import tri_prod_fast, tensor_prod_3d
from tri_loop_part6_scattering_chsh_v0 import build_H_and_M8, step_tri


# --- 八元数演算ヘルパー (積表 O8[a, b, c] = <e_a * e_b, e_c>) ---
def oct_mul(O8, x, y):
    # (x * y)_c = sum_{a,b} x_a y_b O8[a, b, c]  -- 確認: make_mult_table(8) の添字順
    return np.einsum("a,b,abc->c", x, y, O8)


def oct_conj(x):
    y = -x.copy()
    y[0] = x[0]
    return y


def oct_inv(x):
    n2 = float(np.dot(x, x))
    return oct_conj(x) / max(n2, 1e-300)


def oct_log_and_k(O8, q1, q2):
    """
    [K10] §2.2 の厳密読出し（途中で割らない）：
      u = q1^{-1} q2 = exp(phi + n*theta)
      k = (1 + u)^{-1} (1 - u) = -tanh(w/2)
      D = 1 / |k|
      gamma = cosh(phi) = |cosh(w/2)|^2 + |sinh(w/2)|^2
    """
    u = oct_mul(O8, oct_inv(q1), q2)
    norm_u = float(np.linalg.norm(u))
    phi = float(np.log(max(norm_u, 1e-300)))
    u_unit = u / max(norm_u, 1e-300)
    s_part = float(np.clip(u_unit[0], -1.0, 1.0))
    v_part = u_unit[1:]
    v_norm = float(np.linalg.norm(v_part))
    theta = float(np.arctan2(v_norm, s_part))
    n_dir = v_part / v_norm if v_norm > 1e-15 else np.zeros(7)

    one = np.zeros(8); one[0] = 1.0
    denom = one + u
    numer = one - u
    if np.linalg.norm(denom) > 1e-15:
        k = oct_mul(O8, oct_inv(denom), numer)
        abs_k = float(np.linalg.norm(k))
        D = 1.0 / max(abs_k, 1e-300)
    else:
        k = np.full(8, np.nan)
        abs_k = float("inf")
        D = 0.0

    # [K10] §4.3 恒等式チェック: |cosh(w/2)|^2 + |sinh(w/2)|^2 = cosh(phi) = gamma
    w_c = phi + 1j * theta
    c2 = abs(np.cosh(0.5 * w_c)) ** 2
    s2 = abs(np.sinh(0.5 * w_c)) ** 2
    gamma = float(np.cosh(phi))
    interf_norm = float((c2 - s2) / (c2 + s2))  # = cos(theta) / cosh(phi) = cos(theta)*sqrt(1-v^2)

    return {
        "u": u, "phi": phi, "theta": theta, "n_dir": n_dir,
        "k": k, "abs_k": abs_k, "D": D,
        "gamma": gamma, "c2_plus_s2": float(c2 + s2), "interf_norm": interf_norm,
    }


def extract_q_from_64d(U, O8, channel="bg"):
    """
    64D 状態 U から、外側 8 軸 C=0..7 上の代表八元数 q ∈ O (8成分) を抽出する。
    各 C について、内側 {4,5} ブロックの O8 射影スカラー (c0, cJ) を取る：
      - 実部・虚部の 2 成分（複素数）として読む場合と、
      - 外側 C=0..7 の符号付き振幅ベクトル q_C ∈ R^8 として読む場合の両方を返す。
    """
    U6 = U.reshape(8, 8, 8, 8, 8, 8)
    b_idx = 0 if channel == "bg" else 2
    # 各 C=0..7 ごとの内側 {4,5} 複素成分 z_C = c0_C + i cJ_C
    z = np.zeros(8, dtype=np.complex128)
    for C in range(8):
        blk = np.einsum("AB,AaBc->ac", O8[:, C, :], U6[:, :, C, b_idx, :, :])
        c0 = 0.5 * (blk[4, 4] + blk[5, 5])
        cJ = 0.5 * (blk[5, 4] - blk[4, 5])
        z[C] = c0 + 1j * cJ
    # C=0 の複素数 z[0] を位相基準にした八元数ベクトル q_oct (実8成分) と、複素スカラー z[0]
    return z


def make_probe_from_outer(A_out, M8, phase_shift=0.0, rot_plane=(4, 5)):
    c, s = np.cos(phase_shift), np.sin(phase_shift)
    R = np.eye(8, dtype=np.float64)
    p, q = rot_plane
    R[p, p] = c; R[p, q] = -s
    R[q, p] = s; R[q, q] = c
    M_rot = np.einsum("pa,abc->pbc", R, M8)
    P_in = np.zeros((8, 8, 8), dtype=np.float64)
    P_in[:, 2:4, :] = M_rot[:, 0:2, :]
    P = tensor_prod_3d(A_out, P_in)
    n = float(np.linalg.norm(P))
    return P / n if n > 1e-15 else P


def run():
    t0 = time.time()
    os.makedirs("results", exist_ok=True)
    lines = []

    def log(s=""):
        print(s, flush=True)
        lines.append(s)

    O8 = np.array(make_mult_table(8), dtype=np.float64)
    # make_mult_table(8) の規約確認: e_1 * e_2 の結果
    e = np.eye(8)
    e12 = oct_mul(O8, e[1], e[2])
    idx12 = int(np.argmax(np.abs(e12)))
    H, M8, _ = build_H_and_M8(O8)

    log("=" * 118)
    log("Part III・第 1 論文 根本検証 v3：ルート A（現行 H=O_8⊗M_8 上の [K10] 座標系）vs ルート B（第 1 論文前提の点検）")
    log(f"無パラメータ純粋 Tri(T), 乱数なし / 積表確認: e_1 * e_2 = {e12[idx12]:+.0f} e_{idx12}")
    log("=" * 118)

    # =========================================================================
    # ルート A: 現行 64D (H = O_8 ⊗ M_8) 上で [K10] の関係 u = q1^{-1} q2 を直接計測
    # =========================================================================
    log("\n" + "#" * 100)
    log("# [ルート A] 現行 64D (H = O_8 ⊗ M_8 + プローブ b={2,3}) 上での [K10] 座標系・特殊相対論要件テスト")
    log("#" * 100)

    # --- Test A1: 光円錐 |k| = 1 (θ = π/2) の振幅不一致 φ 不変性と γ = cosh φ ---
    log("\n--- Test A1: 光円錐 |k|=1 (θ_0 = π/2) の φ 不変性 & ローレンツ因子 γ = cosh φ (τ = 0 -> 20) ---")
    log(f"  {'ε_pr':>6} | {'θ(0)→θ(20)':>17} | {'φ(0)→φ(20)':>17} | {'|k|(0)→|k|(20)':>19} | {'γ=coshφ(20)':>11} | {'cosθ/γ(20)':>11}")
    for eps in [0.02, 0.08, 0.20, 0.40]:
        Pr = make_probe_from_outer(O8, M8, phase_shift=0.5 * np.pi)
        U = (H + eps * Pr) / np.linalg.norm(H + eps * Pr)
        z_bg0 = extract_q_from_64d(U, O8, "bg")
        z_pr0 = extract_q_from_64d(U, O8, "pr")
        # 複素数 z[0] を 8D ベクトル (Re, Im, 0..0) として [K10] の u = q1^{-1} q2 を計算
        q1_0 = np.zeros(8); q1_0[0], q1_0[1] = z_bg0[0].real, z_bg0[0].imag
        q2_0 = np.zeros(8); q2_0[0], q2_0[1] = z_pr0[0].real, z_pr0[0].imag
        r0 = oct_log_and_k(O8, q1_0, q2_0)
        for _ in range(20):
            U, _ = step_tri(U)
        z_bg20 = extract_q_from_64d(U, O8, "bg")
        z_pr20 = extract_q_from_64d(U, O8, "pr")
        q1_20 = np.zeros(8); q1_20[0], q1_20[1] = z_bg20[0].real, z_bg20[0].imag
        q2_20 = np.zeros(8); q2_20[0], q2_20[1] = z_pr20[0].real, z_pr20[0].imag
        r20 = oct_log_and_k(O8, q1_20, q2_20)
        log(
            f"  {eps:6.2f} | {r0['theta']:+7.4f}->{r20['theta']:+7.4f} | "
            f"{r0['phi']:+7.4f}->{r20['phi']:+7.4f} | "
            f"{r0['abs_k']:8.5f}->{r20['abs_k']:8.5f} | {r20['gamma']:11.6f} | {r20['interf_norm']:+11.6f}"
        )

    # --- Test A2: 1 粒子の並進（結合距離 D = 1/|k| は τ で動くか、止まるか？） ---
    log("\n--- Test A2: 結合距離 D(τ) = 1/|k(τ)| の時間発展 (ε=0.08, δθ=0.30, τ=0..20) ---")
    log(f"  {'τ':>3} | {'φ(τ)':>10} | {'θ(τ)':>10} | {'|k(τ)|':>10} | {'D=1/|k|':>10} | {'γ=coshφ':>10} | {'cosθ/γ':>10}")
    Pr = make_probe_from_outer(O8, M8, phase_shift=0.30)
    U = (H + 0.08 * Pr) / np.linalg.norm(H + 0.08 * Pr)
    for st in range(0, 21):
        if st in (0, 2, 4, 6, 10, 14, 20):
            zb = extract_q_from_64d(U, O8, "bg")[0]
            zp = extract_q_from_64d(U, O8, "pr")[0]
            q1 = np.zeros(8); q1[0], q1[1] = zb.real, zb.imag
            q2 = np.zeros(8); q2[0], q2[1] = zp.real, zp.imag
            r = oct_log_and_k(O8, q1, q2)
            log(
                f"  {st:3d} | {r['phi']:+10.6f} | {r['theta']:+10.6f} | "
                f"{r['abs_k']:10.6f} | {r['D']:10.6f} | {r['gamma']:10.6f} | {r['interf_norm']:+10.6f}"
            )
        if st < 20:
            U, _ = step_tri(U)

    # --- Test A3: 空間 3 方向 (m, n, m×n) の生成テスト (外側 O_8 に e_1 と e_2 の両方を乗せる) ---
    log(f"\n--- Test A3: 外側 O_8 に e_1 と e_2 を入れたとき第 3 方向 e_{idx12} = e_1*e_2 が自発生成されるか (τ=0..20) ---")
    A_12 = np.zeros_like(O8)
    A_12[:, 0, :] = 1.0 * O8[:, 0, :]
    A_12[:, 1, :] = 0.4 * O8[:, 1, :]
    A_12[:, 2, :] = 0.4 * O8[:, 2, :]
    Pr12 = make_probe_from_outer(A_12, M8, phase_shift=0.30)
    U = (H + 0.08 * Pr12) / np.linalg.norm(H + 0.08 * Pr12)
    log(f"  {'τ':>3} | {'E_pr(C=0)':>11} | {'E_pr(C=1)':>11} | {'E_pr(C=2)':>11} | {'E_pr(C='+str(idx12)+': m×n)':>15} | {'E_pr(others)':>13}")
    for st in range(0, 21):
        if st in (0, 1, 2, 4, 10, 20):
            U6 = U.reshape(8, 8, 8, 8, 8, 8)
            ec = [float(np.sum(U6[:, :, C, 2:4, :, :] ** 2)) for C in range(8)]
            e_oth = sum(ec[c] for c in range(8) if c not in (0, 1, 2, idx12))
            log(f"  {st:3d} | {ec[0]:11.4e} | {ec[1]:11.4e} | {ec[2]:11.4e} | {ec[idx12]:15.4e} | {e_oth:13.4e}")
        if st < 20:
            U, _ = step_tri(U)

    # =========================================================================
    # ルート B: 第 1 論文の前提点検（M_8 複素面ロックが四元数・空間 3 次元を殺していないか？）
    # =========================================================================
    log("\n" + "#" * 100)
    log("# [ルート B] 第 1 論文の前提点検：M_8 複素面ロック vs 元の O_8 結晶における非可換 2 軸 (m, n -> m×n)")
    log("#" * 100)

    # --- Test B1: H = O_8 ⊗ M_8 の内側で、M_8 ({4,5} 面) に直交する {6,7} 面にプローブ/摂動を入れる ---
    log("\n--- Test B1: H = O_8 ⊗ M_8 の内側に直交複素面 {6,7} の回転/成分を入れたときの生存テスト (τ=0..10) ---")
    # M_8 の {4,5} ブロックを {6,7} へコピーした直交複素構造 M_orth を b={0,1} と b={2,3} の両方で試す
    M_orth = np.zeros((8, 8, 8), dtype=np.float64)
    M_orth[6:8, 0:2, 6:8] = M8[4:6, 0:2, 4:6]
    P_orth_bg = tensor_prod_3d(O8, M_orth); P_orth_bg /= np.linalg.norm(P_orth_bg)

    M_orth_pr = np.zeros((8, 8, 8), dtype=np.float64)
    M_orth_pr[6:8, 2:4, 6:8] = M8[4:6, 0:2, 4:6]
    P_orth_pr = tensor_prod_3d(O8, M_orth_pr); P_orth_pr /= np.linalg.norm(P_orth_pr)

    for label, P_add, b_sl in [
        ("B1a: 背景チャネル b={0,1} の直交面 {6,7}", P_orth_bg, slice(0, 2)),
        ("B1b: 粒子チャネル b={2,3} の直交面 {6,7}", P_orth_pr, slice(2, 4)),
    ]:
        log(f"\n  [{label}] (ε = 0.15)")
        log(f"    {'τ':>3} | {'E({4,5}面)':>12} | {'E({6,7}直交面)':>15} | {'E(交差 {4,5}×{6,7})':>20}")
        U = (H + 0.15 * P_add) / np.linalg.norm(H + 0.15 * P_add)
        for st in range(0, 11):
            if st in (0, 1, 2, 3, 5, 10):
                U6 = U.reshape(8, 8, 8, 8, 8, 8)
                sub = U6[:, :, :, b_sl, :, :]
                e45 = float(np.sum(sub[:, 4:6, :, :, :, 4:6] ** 2))
                e67 = float(np.sum(sub[:, 6:8, :, :, :, 6:8] ** 2))
                ecross = float(np.sum(sub[:, 4:6, :, :, :, 6:8] ** 2) + np.sum(sub[:, 6:8, :, :, :, 4:6] ** 2))
                log(f"    {st:3d} | {e45:12.4e} | {e67:15.4e} | {ecross:20.4e}")
            if st < 10:
                U, _ = step_tri(U)

    # --- Test B2: 第 1 速報の元結晶 O_8 (8D) そのものに 2 軸 e_1, e_2 の欠陥/非対称を入れたとき ---
    log(f"\n--- Test B2: 第 1 速報の元結晶 O_8 (8D) に (e_1, e_2) 欠陥を入れたとき第 3 軸 e_{idx12} が自発生成されるか ---")
    T8 = O8.copy()
    T8[0, 1, 1] *= 1.10  # e_1 方向欠陥
    T8[0, 2, 2] *= 0.90  # e_2 方向欠陥
    T8 /= np.linalg.norm(T8)
    log(f"  {'τ':>3} | {'E(C=0)':>10} | {'E(C=1)':>10} | {'E(C=2)':>10} | {'E(C='+str(idx12)+':e1*e2)':>14} | {'E(C=4..7 avg)':>13} | {'非対称 E(e1*e2)-avg':>19}")
    for st in range(0, 21):
        if st in (0, 1, 2, 3, 5, 10, 15, 20):
            ec = [float(np.sum(T8[:, c, :] ** 2)) for c in range(8)]
            oths = [ec[c] for c in range(8) if c not in (0, 1, 2, idx12)]
            avg_o = float(np.mean(oths))
            log(f"  {st:3d} | {ec[0]:10.6f} | {ec[1]:10.6f} | {ec[2]:10.6f} | {ec[idx12]:14.6f} | {avg_o:13.6f} | {ec[idx12]-avg_o:+19.6e}")
        if st < 20:
            T8 = tri_prod_fast(T8)
            n = float(np.linalg.norm(T8))
            if n > 1e-30:
                T8 /= n

    log(f"\nDone in {time.time() - t0:.2f}s.")
    out_path = "results/tri_loop_sr_and_coord_audit_v3.txt"
    with open(out_path, "w", encoding="utf-8") as f:
        f.write("\n".join(lines) + "\n")
    print(f"Saved {out_path}")


if __name__ == "__main__":
    run()
