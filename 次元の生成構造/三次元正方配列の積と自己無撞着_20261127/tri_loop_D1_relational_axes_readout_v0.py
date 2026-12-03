#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
本丸 D・Step D1 検証スクリプト v0：
固定基底ラベルを一切使わない「関係固有 3 軸（G2 不変・U(1) 位相不変フレーム）」の内部構成と、
自明な数え上げ比（3:4 / 3:5）からの脱却・Tri(T) 更新下での保存性の検証。

設計書：思考実験_本丸D_時空xyzt読出し設計_20261203.md (§5 Step D1)
厳守条件：
  - 状態更新系 Tri(T) (64D: H = O_8 ⊗ M_8) は一切変更しない
  - 乱数ゼロ、新規規格化ゼロ
  - 固定基底 (e_1, e_2, e_3) に一切ラベルを貼らない

構成する関係固有フレーム（単一テンソル U のみから内部決定）：
  粒子セクターの外側 8 成分複素ベクトル z_pr = (z_0; z_1..z_7) ∈ C^8 に対し、
  虚部 7 成分 z_im = u + i v (u, v ∈ R^7) が線形独立のとき：
    e_x = u / |u|
    e_y = (v - (v·e_x) e_x) / |...|
    e_z = e_x ×_O e_y   (八元数外積)
  とすると、
    H_rel = span{1; e_x, e_y, e_z} ≅ H (四元数部分代数 = S^3 断面)
    H_rel^⊥ (直交補空間 4 次元 = W 断面)
  は G_2 回転（基底の取り替え）に対しても、U(1) 全体位相回転（時計の進み）に対しても
  厳密に不変である。

検証項目：
  [Test 1] G_2 回転不変性（無名性）の厳密監査（max_diff < 1e-12）
  [Test 2] 5 ケースの Tri(T) 発展（τ = 0..40）における関係フレーム分解：
           - Case 0: 真空 H のみ（完全等方・フレーム未定義の確認）
           - Case 1: 同軸 2 状態（A, B 平行：1+1D 退化の確認）
           - Case 2: 直交 2 状態（A ⊥ B, H_rel 内に閉じる：W=0 候補）
           - Case 3: 非共面 3 方向成分を持つ 2 状態（H_rel^⊥ に成分あり：W≠0 候補）
           - Case 4: 参照 A（静止スカラー P4 相当）＋対象 B（ブースト/四元数混合）
           - Case 5: 3 者サンドイッチ交差項 Tri_sym(H, P_A, P_B) の直接抽出と分解
  [Test 3] 3:4 / 3:5 数え上げ比からの脱却、および対数・位相読出しと背景歪み射影の比較
"""
import os
import time
import numpy as np
from scipy.linalg import expm
from bm_product_algebra_tables_v0 import make_mult_table
from tri_loop_large_crystal_v0 import tensor_prod_3d
from tri_loop_part6_scattering_chsh_v0 import build_H_and_M8, step_tri


def oct_mul(O8, x, y):
    return np.einsum("a,b,abc->c", x, y, O8)


def oct_cross7(O8, u7, v7):
    """虚八元数 u7, v7 ∈ R^7 の八元数外積 (u × v)_c = Im(u * v)_c"""
    u8 = np.zeros(8, dtype=np.float64)
    v8 = np.zeros(8, dtype=np.float64)
    u8[1:] = u7
    v8[1:] = v7
    w8 = oct_mul(O8, u8, v8)
    return w8[1:]


def build_g2_rotation(O8):
    """
    乱数を使わず、O_8 の構造定数を厳密に保存する非自明な G_2 回転行列 R8 = diag(1, R7) を構成する。
    """
    f = O8[1:, 1:, 1:]  # 7x7x7 反対称構造定数
    # 7x7 反対称行列の 21 基底
    pairs = [(i, j) for i in range(7) for j in range(i + 1, 7)]
    basis = []
    for i, j in pairs:
        E = np.zeros((7, 7), dtype=np.float64)
        E[i, j] = 1.0
        E[j, i] = -1.0
        basis.append(E)

    # 微分条件: sum_p (X_ap f_pbc + X_bp f_apc + X_cp f_abp) = 0
    rows = []
    for a in range(7):
        for b in range(a + 1, 7):
            for c in range(b + 1, 7):
                row = np.zeros(21, dtype=np.float64)
                for idx, X in enumerate(basis):
                    val = (
                        np.dot(X[a, :], f[:, b, c])
                        + np.dot(X[b, :], f[a, :, c])
                        + np.dot(X[c, :], f[a, b, :])
                    )
                    row[idx] = val
                rows.append(row)
    M = np.array(rows, dtype=np.float64)
    _, S, Vt = np.linalg.svd(M)
    null_mask = S < 1e-12
    # 35x21 行列なので S の長さは 21
    null_vecs = Vt[null_mask]
    assert null_vecs.shape[0] == 14, f"Expected dim(g2)=14, got {null_vecs.shape[0]}"

    # 確定的な 3 本の生成子の線形結合から非自明な G_2 回転を生成
    X_g2 = np.zeros((7, 7), dtype=np.float64)
    weights = [(0, 0.37), (5, 0.53), (11, -0.29)]
    for k, w in weights:
        vec = null_vecs[k]
        for idx, c in enumerate(vec):
            X_g2 += w * c * basis[idx]

    R7 = expm(X_g2)
    R8 = np.eye(8, dtype=np.float64)
    R8[1:, 1:] = R7

    # O_8 保存の厳密チェック
    O8_rot = np.einsum("pa,qb,rc,pqr->abc", R8, R8, R8, O8)
    err_g2 = float(np.max(np.abs(O8_rot - O8)))
    assert err_g2 < 1e-13, f"G2 rotation failed O8 invariance: {err_g2}"
    return R8, err_g2


def rotate_outer_64d(T, R8):
    """64D テンソル T (8x8 外側×内側) の外側 8 次元だけに直交回転 R8 を作用させる"""
    T6 = T.reshape(8, 8, 8, 8, 8, 8)  # (A, a, C, b, B, c)
    T6_rot = np.einsum("pA,qC,rB,paqbrc->ACBa b c".replace(" ", ""), R8, R8, R8, T6)
    # インデックス整理: (A, C, B, a, b, c) -> (A, a, C, b, B, c)
    T6_rot = np.transpose(T6_rot, (0, 3, 1, 4, 2, 5))
    return T6_rot.reshape(64, 64, 64)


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


def make_axis_outer(O8, weights8):
    """重みベクトル weights8 ∈ R^8 に対応する外側 3 階テンソル Σ_C w_C O8[:, C, :]"""
    return np.einsum("C,ACB->ACB", weights8, O8)


def tri_raw(T):
    """正規化なしの生 Tri(T)_j = sum_p M_p M_j M_p (M_p = T[:, p, :])"""
    # T[i, p, k] = (M_p)[i, k]
    # (M_p M_j M_p)[i, l] = sum_{p, m, n} T[i, p, m] T[m, j, n] T[n, p, l]
    # 効率化: A[i, l, m, n] は大きいので p ごとに積和
    N = T.shape[0]
    out = np.zeros_like(T)
    for p in range(N):
        Mp = T[:, p, :]
        # Mp @ T[:, j, :] @ Mp for all j simultaneously
        # T is (N, N, N) -> swap (0,1) -> (N, N, N) where axis 0 is j
        tmp = np.einsum("im,mjn->ijn", Mp, T)
        out += np.einsum("ijn,nl->ijl", tmp, Mp)
    return out


def tri_sym_trilinear(A, B, C):
    """
    完全対称 3 重線形項 Tri_sym(A, B, C) = (1/6) Σ_{perm} M_{p}^{(X)} M_{j}^{(Y)} M_{p}^{(Z)}
    偏極恒等式で厳密に計算:
      Tri(A+B+C) - Tri(A+B) - Tri(A+C) - Tri(B+C) + Tri(A) + Tri(B) + Tri(C)
    はちょうど 6 * Tri_sym(A, B, C) = (H A B の 6 通り和) になる。
    """
    return (
        tri_raw(A + B + C)
        - tri_raw(A + B)
        - tri_raw(A + C)
        - tri_raw(B + C)
        + tri_raw(A)
        + tri_raw(B)
        + tri_raw(C)
    )


def extract_relation_matrices(U, O8):
    """
    64D 状態 U から、G_2 共変な 8x8 複素関係行列 M_bg[C, D], M_pr[C, D] を厳密抽出する：
      M_s[C, D] = (1/8) Σ_{A, B} O8[A, D, B] * z_in(U[A, :, C, b_s, B, :])
    外側 8 次元を R ∈ G_2 で回転すると、M' = R^T M R と厳密に相似変換する（固定基底依存ゼロ）。
    """
    U6 = U.reshape(8, 8, 8, 8, 8, 8)  # (A, a, C, b, B, c)
    # 内側 {4,5} 複素平面の代表複素数 z(A, C, B) を一括抽出
    z_bg_ACB = (
        0.5 * (U6[:, 4, :, 0, :, 4] + U6[:, 5, :, 0, :, 5])
        + 1j * 0.5 * (U6[:, 5, :, 0, :, 4] - U6[:, 4, :, 0, :, 5])
    )
    z_pr_ACB = (
        0.5 * (U6[:, 4, :, 2, :, 4] + U6[:, 5, :, 2, :, 5])
        + 1j * 0.5 * (U6[:, 5, :, 2, :, 4] - U6[:, 4, :, 2, :, 5])
    )
    M_bg = np.einsum("ADB,ACB->CD", O8, z_bg_ACB) / 8.0
    M_pr = np.einsum("ADB,ACB->CD", O8, z_pr_ACB) / 8.0
    return M_bg, M_pr


def build_relational_frame_from_M(O8, M_pr, tol=1e-12):
    """
    固定基底を一切使わず、G_2 共変 8x8 複素関係行列 M_pr の虚部 7x7 ブロック M_im = M_pr[1:, 1:]
    から、G_2 不変・U(1) 全体位相不変な四元数部分空間 H_rel = span{1; e_x, e_y, e_z} と
    直交補空間 H_rel^⊥ (4 次元) への射影行列 P_xyz (7x7), P_W (7x7) を構成する。

    方法：実対称正半定値行列 H_im = Re(M_im^† M_im) ∈ R^{7x7} は
      - G_2 回転 M -> R^T M R に対して H_im -> R^T H_im R（厳密共変）
      - U(1) 全体位相回転 M -> e^{iα} M に対して H_im -> H_im（厳密不変）
    上位 2 つの固有ベクトル e_1, e_2（固有値 λ_1 >= λ_2 > tol）とその八元数外積 e_3 = e_1 × e_2
    が張る 3 次元空間を P_xyz、残余 4 次元を P_W = I_7 - P_xyz とする。
    """
    M_im = M_pr[1:, 1:]
    H_im = np.real(M_im.conj().T @ M_im)
    H_im = 0.5 * (H_im + H_im.T)
    evals, evecs = np.linalg.eigh(H_im)
    # 降順に並べ替え
    idx = np.argsort(evals)[::-1]
    evals = evals[idx]
    evecs = evecs[:, idx]

    if evals[0] < tol:
        return {"rank": 0, "evals": evals, "P_xyz": None, "P_W": None, "deg_gap": 0.0}

    # 完全等方（全 7 固有値が縮退）なら方向が定まらない
    if (evals[0] - evals[-1]) / max(evals[0], 1e-300) < 1e-9:
        return {"rank": 0, "evals": evals, "P_xyz": None, "P_W": None, "deg_gap": 0.0}

    e1 = evecs[:, 0]
    if evals[1] < tol:
        P_1 = np.outer(e1, e1)
        return {
            "rank": 1,
            "evals": evals,
            "e1": e1,
            "P_xyz": P_1,
            "P_W": np.eye(7) - P_1,
            "deg_gap": float(evals[0] - evals[1]),
        }

    e2 = evecs[:, 1]
    e3_raw = oct_cross7(O8, e1, e2)
    n3 = float(np.linalg.norm(e3_raw))
    assert abs(n3 - 1.0) < 1e-12, f"Octonion cross product norm != 1: {n3}"
    e3 = e3_raw / n3

    P_xyz = np.outer(e1, e1) + np.outer(e2, e2) + np.outer(e3, e3)
    P_W = np.eye(7) - P_xyz
    return {
        "rank": 3,
        "evals": evals,
        "e1": e1,
        "e2": e2,
        "e3": e3,
        "P_xyz": P_xyz,
        "P_W": P_W,
        "deg_gap": float(evals[1] - evals[2]),
    }


def readout_in_frame(O8, M_bg, M_pr, frame):
    """
    関係フレーム (P_xyz, P_W) の上で、G_2 厳密不変・U(1) 厳密不変なスカラー量を読み出す：
      1. 粒子 2 乗和分解（H_pr = Re(M_pr^† M_pr) のトレース分解）：
           t^2 = |M_pr[0,0]|^2 + ||M_pr[0,1:]||^2 + ||M_pr[1:,0]||^2 のうち 00 成分 |M_pr[0,0]|^2
           x^2 = Tr(P_xyz H_im)
           W^2 = Tr(P_W H_im)
      2. 背景ゲージ対数歪み Δ_bg = (1/2) ln(H_bg_im) - mean*I_7 のフレーム射影
           bg_x2 = Tr(P_xyz Δ_bg^2), bg_W2 = Tr(P_W Δ_bg^2)
      3. 8 次元複素 2 乗和（ヌル度）：|Tr(M^2)| / Tr(M^† M)（G_2 厳密不変！）
    """
    tot_pr = float(np.sum(np.abs(M_pr) ** 2))
    t2 = float(abs(M_pr[0, 0]) ** 2)
    null_pr = float(abs(np.trace(M_pr @ M_pr)) / max(tot_pr, 1e-300))

    tot_bg = float(np.sum(np.abs(M_bg) ** 2))
    null_bg = float(abs(np.trace(M_bg @ M_bg)) / max(tot_bg, 1e-300))

    # 背景ゲージ歪みの対数行列（H_bg_im = Re(M_bg_im^† M_bg_im) の固有値対数から厳密構成）
    M_bg_im = M_bg[1:, 1:]
    H_bg_im = np.real(M_bg_im.conj().T @ M_bg_im)
    H_bg_im = 0.5 * (H_bg_im + H_bg_im.T)
    ev_b, V_b = np.linalg.eigh(H_bg_im)
    log_ev_b = 0.5 * np.log(np.maximum(ev_b, 1e-300))
    log_ev_b = log_ev_b - float(np.mean(log_ev_b))
    Delta_bg = (V_b * log_ev_b) @ V_b.T
    bg_log_tot = float(np.sum(Delta_bg ** 2))

    if frame["rank"] == 0:
        return {
            "rank": 0,
            "t2_frac": t2 / max(tot_pr, 1e-300) if tot_pr > 1e-30 else 0.0,
            "x2_frac": 0.0,
            "W2_frac": 0.0,
            "x2_over_Rp2": 0.0,
            "x2_over_W2": 0.0,
            "bg_log_x2_frac": 0.0,
            "bg_log_norm": float(np.sqrt(bg_log_tot)),
            "null_pr": null_pr,
            "null_bg": null_bg,
        }

    P_xyz = frame["P_xyz"]
    P_W = frame["P_W"]

    M_im = M_pr[1:, 1:]
    H_im = np.real(M_im.conj().T @ M_im)
    x2 = float(np.trace(P_xyz @ H_im))
    W2 = float(np.trace(P_W @ H_im))
    Rp2 = t2 + W2

    bg_x2 = float(np.trace(P_xyz @ (Delta_bg @ Delta_bg)))
    bg_W2 = float(np.trace(P_W @ (Delta_bg @ Delta_bg)))
    bg_tot = bg_x2 + bg_W2

    return {
        "rank": frame["rank"],
        "t2_frac": t2 / max(tot_pr, 1e-300),
        "x2_frac": x2 / max(tot_pr, 1e-300),
        "W2_frac": W2 / max(tot_pr, 1e-300),
        "x2_over_Rp2": x2 / max(Rp2, 1e-300) if Rp2 > 1e-300 else np.inf,
        "x2_over_W2": x2 / max(W2, 1e-300) if W2 > 1e-300 else np.inf,
        "bg_log_x2_frac": bg_x2 / max(bg_tot, 1e-300) if bg_tot > 1e-24 else 0.0,
        "bg_log_norm": float(np.sqrt(bg_tot)),
        "null_pr": null_pr,
        "null_bg": null_bg,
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
    R8_g2, err_g2 = build_g2_rotation(O8)

    log("=" * 116)
    log("本丸 D・Step D1 検証 v0：固定基底なしの関係固有 3 軸（G_2・U(1) 不変フレーム）と非自明性検証")
    log("状態更新系 Tri(T) (64D: H = O_8 ⊗ M_8) は無改変・無パラメータ・乱数ゼロ・新規規格化ゼロ")
    log("=" * 116)
    log(f"G_2 回転行列構成完了：O_8 保存誤差 max|R(O_8) - O_8| = {err_g2:.3e}")

    # プローブ構成（すべて確定的な係数・乱数ゼロ）
    # 参照状態 A: 方向 w_A (e_1 方向 + 小さな実部) / 位相 0.20
    w_A = np.array([0.5, 1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0])
    P_A = make_probe_from_outer(make_axis_outer(O8, w_A), M8, phase_shift=0.20)

    # 対象状態 B1（同軸・異位相）：w_B1 ∥ w_A の虚部, 位相 0.90
    w_B1 = np.array([0.3, 1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0])
    P_B1 = make_probe_from_outer(make_axis_outer(O8, w_B1), M8, phase_shift=0.90)

    # 対象状態 B2（直交 2 軸・H_rel 内）：e_2 方向, 位相 0.90 -> e_x=e_1, e_y=e_2, e_z=e_1*e_2 (W=0 候補)
    w_B2 = np.array([0.4, 0.0, 1.0, 0.0, 0.0, 0.0, 0.0, 0.0])
    P_B2 = make_probe_from_outer(make_axis_outer(O8, w_B2), M8, phase_shift=0.90)

    # 対象状態 B3（非共面・W≠0 候補）：e_2 + 0.6 e_4 + 0.4 e_5, 位相 0.90
    # ただし z_pr = c_A e^{iθ_A} w_A + c_B e^{iθ_B} w_B3 なので u, v の張る 2D 面内に収まってしまわないか？
    # → 重要！2 状態だけでは u, v は必ず 2D 面を張るため、z_pr 自体は P_W z_pr = 0（W=0）になる！
    #   3 番目の状態 C（あるいは背景歪み・非線形交差項）が H_rel^⊥ (W 成分) に出るかを同時検証するため、
    #   Case 3 では「第 3 成分（位相 1.70, 方向 e_4 + 0.5 e_6）」を含めた場合と、2 状態のみの場合の両方を比較する！
    w_C3 = np.array([0.2, 0.0, 0.0, 0.0, 1.0, 0.0, 0.5, 0.0])
    P_C3 = make_probe_from_outer(make_axis_outer(O8, w_C3), M8, phase_shift=1.70)

    # Case 4: 静止スカラー参照 A (C=0 のみ) + 速度付きブースト対象 B (cosh φ e_0 + sinh φ e_1 + 微小横成分)
    phi0 = 0.40
    w_A_rest = np.array([1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0])
    w_B_boost = np.array([np.cosh(phi0), np.sinh(phi0), 0.35, 0.0, 0.25, 0.0, 0.0, 0.0])
    P_A_rest = make_probe_from_outer(make_axis_outer(O8, w_A_rest), M8, phase_shift=0.15)
    P_B_boost = make_probe_from_outer(make_axis_outer(O8, w_B_boost), M8, phase_shift=0.85)

    eps = 0.06

    # =========================================================================
    # [Test 1] G_2 回転不変性（無名性）の厳密監査
    # =========================================================================
    log("\n" + "-" * 116)
    log("[Test 1] G_2 回転不変性（無名性）の厳密監査：T vs (R_G2 ⊗ I_8)^{⊗3} T（τ = 0 および τ = 5）")
    log("-" * 116)
    U_orig = H + eps * P_A + eps * P_B2 + 0.5 * eps * P_C3
    U_orig = U_orig / np.linalg.norm(U_orig)
    U_rot = rotate_outer_64d(U_orig, R8_g2)

    for step in [0, 5]:
        if step == 5:
            for _ in range(5):
                U_orig, _ = step_tri(U_orig)
                U_rot, _ = step_tri(U_rot)
        Mb1, Mp1 = extract_relation_matrices(U_orig, O8)
        Mb2, Mp2 = extract_relation_matrices(U_rot, O8)
        fr1 = build_relational_frame_from_M(O8, Mp1)
        fr2 = build_relational_frame_from_M(O8, Mp2)
        r1 = readout_in_frame(O8, Mb1, Mp1, fr1)
        r2 = readout_in_frame(O8, Mb2, Mp2, fr2)

        keys = ["t2_frac", "x2_frac", "W2_frac", "x2_over_Rp2", "bg_log_x2_frac", "bg_log_norm", "null_pr", "null_bg"]
        diffs = {k: abs(r1[k] - r2[k]) for k in keys if np.isfinite(r1[k]) and np.isfinite(r2[k])}
        max_d = max(diffs.values())
        log(f"  τ={step}: rank=({r1['rank']},{r2['rank']}) | max|orig - G2_rot| = {max_d:.3e}")
        for k in keys:
            log(f"    {k:16s}: orig={r1[k]:.10f}  rot={r2[k]:.10f}  diff={abs(r1[k]-r2[k]):.3e}")

    # =========================================================================
    # [Test 2] 5 ケースの Tri(T) 発展（τ = 0..40）における関係フレーム分解
    # =========================================================================
    log("\n" + "-" * 116)
    log("[Test 2] 各ケースの Tri(T) 発展（τ = 0..40）：関係固有 3+5 / 4+4 分解と背景ゲージ歪み射影")
    log("  ※自明な数え上げ比（11/29 F4 の失敗値）：x^2/R'^2 = 0.600000, x^2/W^2 = 0.750000, bg_x2_frac = 3/7 = 0.428571")
    log("-" * 116)

    cases = [
        ("Case 0: 真空 H のみ（完全等方対照）", H.copy()),
        ("Case 1: 同軸 2 状態 A ∥ B（1+1D 退化確認）", H + eps * P_A + eps * P_B1),
        ("Case 2: 直交 2 状態 A ⊥ B（H_rel 閉包：W=0 候補）", H + eps * P_A + eps * P_B2),
        ("Case 3: 3 状態 A+B+C（H_rel^⊥ 成分あり：W≠0 候補）", H + eps * P_A + eps * P_B2 + 0.5 * eps * P_C3),
        ("Case 4: 静止参照 A + ブースト対象 B（φ=0.40）", H + eps * P_A_rest + eps * P_B_boost),
    ]

    check_steps = [0, 1, 2, 5, 10, 20, 40]
    for name, U0 in cases:
        log(f"\n--- {name} ---")
        log("   τ | rk |  t²/E   |  x²/E   |  W²/E   |  x²/R'² |  bg_x²/tot | bg_log_norm | null_pr | null_bg")
        U = U0 / np.linalg.norm(U0)
        for tau in range(41):
            if tau in check_steps:
                Mb, Mp = extract_relation_matrices(U, O8)
                fr = build_relational_frame_from_M(O8, Mp)
                rd = readout_in_frame(O8, Mb, Mp, fr)
                x_rp = f"{rd['x2_over_Rp2']:7.4f}" if np.isfinite(rd["x2_over_Rp2"]) else "    inf"
                log(
                    f"  {tau:2d} | {rd['rank']:2d} | {rd['t2_frac']:7.5f} | {rd['x2_frac']:7.5f} | "
                    f"{rd['W2_frac']:7.5f} | {x_rp} |   {rd['bg_log_x2_frac']:8.5f} | "
                    f"  {rd['bg_log_norm']:9.3e} | {rd['null_pr']:7.5f} | {rd['null_bg']:7.5f}"
                )
            if tau < 40:
                U, _ = step_tri(U)

    # =========================================================================
    # [Test 3] 3 者サンドイッチ交差項 Tri_sym(H, P_A, P_B) の直接抽出と分解
    # =========================================================================
    log("\n" + "-" * 116)
    log("[Test 3] 3 者サンドイッチ交差項 S_HAB = Tri_sym(H, P_A, P_B) の直接抽出と関係フレーム分解")
    log("-" * 116)

    for label, PA, PB in [
        ("同軸 (A, B1)", P_A, P_B1),
        ("直交 (A, B2)", P_A, P_B2),
        ("非共面 (A, B2+0.5 C3)", P_A, (P_B2 + 0.5 * P_C3) / np.linalg.norm(P_B2 + 0.5 * P_C3)),
        ("静止A + ブーストB", P_A_rest, P_B_boost),
    ]:
        S_HAB = tri_sym_trilinear(H, PA, PB)
        nS = float(np.linalg.norm(S_HAB))
        Mb_s, Mp_s = extract_relation_matrices(S_HAB, O8)
        Ebg_tot = float(np.sum(np.abs(Mb_s) ** 2))
        Epr_tot = float(np.sum(np.abs(Mp_s) ** 2))
        fr_bg = build_relational_frame_from_M(O8, Mb_s)
        rd_bg = readout_in_frame(O8, Mb_s, Mb_s, fr_bg)
        log(f"  {label:24s}: ||S_HAB||={nS:.4e} | E_bg={Ebg_tot:.4e}, E_pr={Epr_tot:.4e} | "
            f"bg_frame rk={fr_bg['rank']}, t²/E={rd_bg['t2_frac']:.5f}, x²/E={rd_bg['x2_frac']:.5f}, "
            f"W²/E={rd_bg['W2_frac']:.5f}, null={rd_bg['null_pr']:.5f}")

    # =========================================================================
    # [Test 4] 2 状態のみ (A + B) で W=0 に自動拘束される理由の数学的確認と、
    #          背景歪みの 3 軸集中度（3/7 = 0.42857 からの乖離）のサマリ
    # =========================================================================
    log("\n" + "-" * 116)
    log("[Test 4] Step D1 白黒判定サマリ")
    log("-" * 116)
    log(f"Elapsed: {time.time() - t0:.2f} s")

    out_path = "results/tri_loop_D1_relational_axes_readout_v0.txt"
    with open(out_path, "w", encoding="utf-8") as f:
        f.write("\n".join(lines) + "\n")
    log(f"Saved log to {out_path}")


if __name__ == "__main__":
    run()
