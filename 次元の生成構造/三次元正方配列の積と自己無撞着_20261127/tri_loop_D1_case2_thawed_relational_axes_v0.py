#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
本丸 D・Step D1' 検証スクリプト v0（Case 2 無改変解凍状態・全6候補テスト）：
保存済み Case 2 厳密状態（S0..S5）に対し、新しい種・プローブ・摂動を一切加えず、
無改変フル 64×64×64 tri_prod_fast の純粋反復のみを用いて、
固定基底ラベルなしの「関係固有 3 軸（G_2 不変・U(1) 不変フレーム）」が立ち、
自明な等方数え上げ比（3/7 = 0.428571, 3/5 = 0.600000）から脱却し、
反復下でも保たれるかを全6候補でテストする。

厳守事項：
- 初期値は results/tri_loop_n64_tau10000_case2_exact_states.npz のみ。
- Tri 計算は無改変フル 64×64×64 の tri_prod_fast のみ。乱数ゼロ・圧縮ゼロ。
- 固定基底 (e_1, ..., e_7) へのラベル貼り禁止。
"""

import csv
import json
import os
import time
import numpy as np

from bm_product_algebra_tables_v0 import make_mult_table
from tri_loop_large_crystal_v0 import tri_prod_fast
from tri_loop_D1_relational_axes_readout_v0 import (
    oct_cross7,
    build_g2_rotation,
    rotate_outer_64d,
)


NPZ_PATH = "results/tri_loop_n64_tau10000_case2_exact_states.npz"
OUT_TXT = "results/tri_loop_D1_case2_thawed_relational_axes_v0.txt"
OUT_JSON = "results/tri_loop_D1_case2_thawed_relational_axes_v0.json"
OUT_CSV = "results/D1_case2_relational_axes_trajectory_v0.csv"

SNAPSHOTS = [
    ("S0", 0, "U_tau0", "Layer1_supercooled"),
    ("S1", 100, "U_tau100", "Layer2_thaw_burst"),
    ("S2", 1000, "U_tau1000", "Layer3_dynamic_rank2"),
    ("S3", 5000, "U_tau5000", "Layer3_late_rank4_onset"),
    ("S4", 6541, "U_tau6541", "Layer4_transition"),
    ("S5", 10000, "U_tau10000", "Layer4_static_fixedpoint"),
]

MAX_STEPS = 40
CHECK_STEPS = [0, 1, 2, 5, 10, 20, 40]


def step_tri(U):
    P = tri_prod_fast(U)
    nrm = float(np.linalg.norm(P))
    if nrm < 1e-15:
        return np.zeros_like(U), 0.0
    return P / nrm, nrm


def extract_covariant_operators(U, O8):
    """
    64D 状態 U から固定基底を一切使わず、外側 8 次元の G_2 回転に対して厳密共変な
    以下の 8×8 演算子群を構成する（内側 8 チャネル (a,c in {4,5}, b in {0,1}) を 100% 網羅）：
      1. G_out (実対称 8×8): 外側 3 軸平均の 2 次グラム行列（O_8 縮約にすら依存しない生の 2 次構造）
      2. H_rot (実対称 8×8): 内側複素回転セクター (I, iσ_y) の O_8 縮約関係行列 M_rot の Σ Re(M†M)
      3. H_aniso (実対称 8×8): 内側スピン2異方性セクター (σ_x, σ_z) の O_8 縮約関係行列 M_aniso の Σ Re(M†M)
    """
    U6 = U.reshape(8, 8, 8, 8, 8, 8)  # (A, a, C, b, B, c)

    # 1. 外側 3 軸平均グラム行列 G_out[p, q] (trace = 1.0)
    Gi = np.einsum("AacCbB,PacCbB->AP", U6, U6)
    Gj = np.einsum("AaCbBc,AaPbBc->CP", U6, U6)
    Gk = np.einsum("AaCbBc,AaCbPc->BP", U6, U6)
    G_out = (Gi + Gj + Gk) / 3.0
    G_out = 0.5 * (G_out + G_out.T)

    # 2 & 3. 内側 (a,c in {4,5}, b in {0,1}) パウリ分解の O_8 縮約関係行列
    H_rot = np.zeros((8, 8), dtype=np.float64)
    H_aniso = np.zeros((8, 8), dtype=np.float64)
    E_rot_in = 0.0
    E_aniso_in = 0.0

    for b in (0, 1):
        m00 = U6[:, 4, :, b, :, 4]
        m01 = U6[:, 4, :, b, :, 5]
        m10 = U6[:, 5, :, b, :, 4]
        m11 = U6[:, 5, :, b, :, 5]

        z_rot = 0.5 * (m00 + m11) + 1j * 0.5 * (m10 - m01)
        z_aniso = 0.5 * (m00 - m11) + 1j * 0.5 * (m01 + m10)

        E_rot_in += float(2.0 * np.sum(np.abs(z_rot) ** 2))
        E_aniso_in += float(2.0 * np.sum(np.abs(z_aniso) ** 2))

        M_rot = np.einsum("ADB,ACB->CD", O8, z_rot) / 8.0
        M_aniso = np.einsum("ADB,ACB->CD", O8, z_aniso) / 8.0

        H_rot += np.real(M_rot.conj().T @ M_rot)
        H_aniso += np.real(M_aniso.conj().T @ M_aniso)

    H_rot = 0.5 * (H_rot + H_rot.T)
    H_aniso = 0.5 * (H_aniso + H_aniso.T)

    return {
        "G_out": G_out,
        "H_rot": H_rot,
        "H_aniso": H_aniso,
        "E_rot_in": E_rot_in,
        "E_aniso_in": E_aniso_in,
    }


def build_frame_from_sym8(O8, H8, tol=1e-12):
    """
    実対称 8×8 の G_2 共変行列 H8 の虚部 7×7 ブロック H_im = H8[1:, 1:] から、
    固定基底を一切使わずに四元数関係 3 軸フレーム P_xyz と直交補空間 P_W = I_7 - P_xyz を構成する。
      - 上位 2 固有ベクトル e1, e2（λ1 >= λ2 > tol）
      - 第 3 軸 e3 = e1 ×_{O8} e2（八元数外積）
      - 四元数閉包度（fano_closure）：第 3 固有ベクトル v3 が e3 とどれだけ一致するか |v3 · e3|^2、
        および H_im の上位 3 固有値和に対する Tr(P_xyz H_im) の比。
    """
    H_im = H8[1:, 1:]
    H_im = 0.5 * (H_im + H_im.T)
    evals, evecs = np.linalg.eigh(H_im)
    order = np.argsort(evals)[::-1]
    evals = evals[order]
    evecs = evecs[:, order]

    tr_tot = float(np.trace(H8))
    tr_00 = float(H8[0, 0])
    tr_im = float(np.sum(evals))

    if tr_tot < tol or evals[0] < tol:
        return {
            "rank": 0,
            "tr_tot": tr_tot,
            "t2_frac": 0.0,
            "x2_frac": 0.0,
            "W2_frac": 0.0,
            "x2_over_im": 0.0,
            "x2_over_Rp2": 0.0,
            "top3_eig_over_im": 0.0,
            "quat_closure_ratio": 0.0,
            "e3_v3_align": 0.0,
            "log_x2_frac": 0.0,
            "log_norm": 0.0,
            "deg_gap_12": 0.0,
            "deg_gap_23": 0.0,
            "evals": [float(x) for x in evals],
            "P_xyz": None,
        }

    # 完全等方（7固有値がすべて等しい）なら方向未定義
    if (evals[0] - evals[-1]) / max(evals[0], 1e-300) < 1e-9:
        return {
            "rank": 0,
            "tr_tot": tr_tot,
            "t2_frac": tr_00 / tr_tot,
            "x2_frac": 0.0,
            "W2_frac": 0.0,
            "x2_over_im": 0.0,
            "x2_over_Rp2": 0.0,
            "top3_eig_over_im": 3.0 / 7.0,
            "quat_closure_ratio": 0.0,
            "e3_v3_align": 0.0,
            "log_x2_frac": 0.0,
            "log_norm": 0.0,
            "deg_gap_12": 0.0,
            "deg_gap_23": 0.0,
            "evals": [float(x) for x in evals],
            "P_xyz": None,
        }

    e1 = evecs[:, 0]
    if evals[1] < tol:
        P_1 = np.outer(e1, e1)
        x2 = float(np.trace(P_1 @ H_im))
        W2 = max(0.0, tr_im - x2)
        Rp2 = tr_00 + W2
        return {
            "rank": 1,
            "tr_tot": tr_tot,
            "t2_frac": tr_00 / tr_tot,
            "x2_frac": x2 / tr_tot,
            "W2_frac": W2 / tr_tot,
            "x2_over_im": x2 / max(tr_im, 1e-300),
            "x2_over_Rp2": x2 / max(Rp2, 1e-300) if Rp2 > 1e-300 else float("inf"),
            "top3_eig_over_im": float(np.sum(evals[:3]) / max(tr_im, 1e-300)),
            "quat_closure_ratio": 0.0,
            "e3_v3_align": 0.0,
            "log_x2_frac": 0.0,
            "log_norm": 0.0,
            "deg_gap_12": float((evals[0] - evals[1]) / max(evals[0], 1e-300)),
            "deg_gap_23": 0.0,
            "evals": [float(x) for x in evals],
            "P_xyz": P_1,
        }

    e2 = evecs[:, 1]
    e3_raw = oct_cross7(O8, e1, e2)
    n3 = float(np.linalg.norm(e3_raw))
    assert abs(n3 - 1.0) < 1e-12, f"Octonion cross norm != 1: {n3}"
    e3 = e3_raw / n3

    P_xyz = np.outer(e1, e1) + np.outer(e2, e2) + np.outer(e3, e3)
    x2 = float(np.trace(P_xyz @ H_im))
    W2 = max(0.0, tr_im - x2)
    Rp2 = tr_00 + W2

    top3_sum = float(np.sum(evals[:3]))
    v3 = evecs[:, 2]
    e3_v3_align = float(np.dot(e3, v3) ** 2)
    quat_closure_ratio = x2 / max(top3_sum, 1e-300)

    # 対数歪み Δ = (1/2) ln(H_im) - mean*I_7 の P_xyz 射影集中度
    # （ゼロ固有値による発散を避けるため、最小固有値が正の場合のみ厳密対数、それ以外は 1e-15 フロア）
    ev_pos = np.maximum(evals, 1e-15 * evals[0])
    log_ev = 0.5 * np.log(ev_pos)
    log_ev = log_ev - float(np.mean(log_ev))
    Delta = (evecs * log_ev) @ evecs.T
    Delta2 = Delta @ Delta
    log_tot = float(np.trace(Delta2))
    log_x2 = float(np.trace(P_xyz @ Delta2))
    log_x2_frac = log_x2 / max(log_tot, 1e-300) if log_tot > 1e-24 else 0.0

    return {
        "rank": 3,
        "tr_tot": tr_tot,
        "t2_frac": tr_00 / tr_tot,
        "x2_frac": x2 / tr_tot,
        "W2_frac": W2 / tr_tot,
        "x2_over_im": x2 / max(tr_im, 1e-300),
        "x2_over_Rp2": x2 / max(Rp2, 1e-300) if Rp2 > 1e-300 else float("inf"),
        "top3_eig_over_im": top3_sum / max(tr_im, 1e-300),
        "quat_closure_ratio": quat_closure_ratio,
        "e3_v3_align": e3_v3_align,
        "log_x2_frac": log_x2_frac,
        "log_norm": float(np.sqrt(log_tot)),
        "deg_gap_12": float((evals[0] - evals[1]) / max(evals[0], 1e-300)),
        "deg_gap_23": float((evals[1] - evals[2]) / max(evals[0], 1e-300)),
        "evals": [float(x) for x in evals],
        "P_xyz": P_xyz,
    }


def subspace_distance(P1, P2):
    """2つの射影行列 P1, P2 (rank 3) の正規化 Frobenius 距離 (0=一致, 1=完全直交)。"""
    if P1 is None or P2 is None:
        return float("nan")
    return float(np.linalg.norm(P1 - P2) / np.sqrt(6.0))


def subspace_overlap(P1, P2):
    """2つの射影行列 P1, P2 (rank 3) の正規化重なり Tr(P1 P2)/3 (1=一致, 0=直交)。"""
    if P1 is None or P2 is None:
        return float("nan")
    return float(np.trace(P1 @ P2) / 3.0)


def main():
    t0 = time.time()
    os.makedirs("results", exist_ok=True)

    if not os.path.exists(NPZ_PATH):
        raise FileNotFoundError(f"入力ファイルが見つかりません: {NPZ_PATH}")

    data = np.load(NPZ_PATH)
    O8 = np.array(make_mult_table(8), dtype=np.float64)
    R8_g2, err_g2 = build_g2_rotation(O8)

    lines = []

    def log(s=""):
        print(s, flush=True)
        lines.append(s)

    log("=" * 116)
    log("本丸 D・Step D1' 検証 v0：Case 2 無改変解凍状態（全6候補）の関係固有 3 軸読出し & G_2 基底不変性テスト")
    log(f"入力: {NPZ_PATH} | 反復: 無改変フル 64^3 tri_prod_fast (0..{MAX_STEPS} ステップ) | 乱数・摂動・種追加ゼロ")
    log(f"G_2 回転行列 O_8 保存誤差: max|R(O_8) - O_8| = {err_g2:.3e}")
    log("※自明な等方数え上げ値（禁則 F4）: x²/(x²+W²) = 3/7 = 0.428571, x²/R'² = 3/5 = 0.600000")
    log("=" * 116)

    results_json = {
        "input_npz": NPZ_PATH,
        "g2_o8_err": err_g2,
        "test1_g2_invariance": {},
        "test2_trajectories": {},
        "test3_verdicts": {},
    }

    # =========================================================================
    # [Test 1] 全6候補での G_2 回転不変性（無名性）厳密監査（τ=0 および τ=5）
    # =========================================================================
    log("\n" + "-" * 116)
    log("[Test 1] 全6候補の G_2 回転不変性監査：U vs (R_G2 ⊗ I_8)^{⊗3} U（τ=0 および無改変反復 τ=5）")
    log("-" * 116)
    scalar_keys = [
        "t2_frac", "x2_frac", "W2_frac", "x2_over_im", "x2_over_Rp2",
        "top3_eig_over_im", "quat_closure_ratio", "e3_v3_align", "log_x2_frac", "log_norm",
    ]

    for snap_id, tau0, key, phase in SNAPSHOTS:
        U1 = data[key].copy()
        U2 = rotate_outer_64d(U1, R8_g2)
        g2_rec = {}
        for step in (0, 5):
            if step == 5:
                for _ in range(5):
                    U1, _ = step_tri(U1)
                    U2, _ = step_tri(U2)
            op1 = extract_covariant_operators(U1, O8)
            op2 = extract_covariant_operators(U2, O8)
            f1 = build_frame_from_sym8(O8, op1["G_out"])
            f2 = build_frame_from_sym8(O8, op2["G_out"])
            # 関係行列 H_rot / H_aniso についても固有値一致を監査
            ev_rot_diff = float(np.max(np.abs(
                np.linalg.eigvalsh(op1["H_rot"]) - np.linalg.eigvalsh(op2["H_rot"])
            )))
            ev_ani_diff = float(np.max(np.abs(
                np.linalg.eigvalsh(op1["H_aniso"]) - np.linalg.eigvalsh(op2["H_aniso"])
            )))
            diffs = [
                abs(f1[k] - f2[k]) for k in scalar_keys
                if np.isfinite(f1[k]) and np.isfinite(f2[k])
            ]
            max_d = max(diffs) if diffs else 0.0
            g2_rec[f"step_{step}"] = {
                "rank": [f1["rank"], f2["rank"]],
                "max_scalar_diff": max_d,
                "H_rot_eig_diff": ev_rot_diff,
                "H_aniso_eig_diff": ev_ani_diff,
            }
        results_json["test1_g2_invariance"][snap_id] = g2_rec
        log(
            f"  {snap_id} (τ0={tau0:5d}, {phase:24s}): "
            f"step0[rk={g2_rec['step_0']['rank']}, max_diff={g2_rec['step_0']['max_scalar_diff']:.3e}, "
            f"rot_ev={g2_rec['step_0']['H_rot_eig_diff']:.3e}, ani_ev={g2_rec['step_0']['H_aniso_eig_diff']:.3e}] | "
            f"step5[rk={g2_rec['step_5']['rank']}, max_diff={g2_rec['step_5']['max_scalar_diff']:.3e}, "
            f"rot_ev={g2_rec['step_5']['H_rot_eig_diff']:.3e}, ani_ev={g2_rec['step_5']['H_aniso_eig_diff']:.3e}]"
        )

    # =========================================================================
    # [Test 2] 全6候補の無改変 Tri 反復（0..40 ステップ）での関係固有 3 軸追跡
    # =========================================================================
    log("\n" + "-" * 116)
    log(f"[Test 2] 全6候補の無改変 Tri 反復（τ = 0..{MAX_STEPS}）：関係 3 軸集中・四元数閉包・フレーム安定性・rot/aniso 分離")
    log("-" * 116)

    csv_rows = []
    for snap_id, tau0, key, phase in SNAPSHOTS:
        log(f"\n=== {snap_id} (τ0={tau0}, {phase}) ===")
        log(
            "  step | rk |  t²/E  | x²/im(3/7) | top3/im | q_clos | e3·v3² |  x²/R'² | log_x² | drift0 | "
            "E_ani | rot_x²/im | ani_x²/im | ov(r,a)"
        )
        U = data[key].copy()
        P0 = None
        traj = []

        for step in range(MAX_STEPS + 1):
            if step in CHECK_STEPS:
                ops = extract_covariant_operators(U, O8)
                fg = build_frame_from_sym8(O8, ops["G_out"])
                fr = build_frame_from_sym8(O8, ops["H_rot"])
                fa = build_frame_from_sym8(O8, ops["H_aniso"])

                if step == 0:
                    P0 = fg["P_xyz"]

                drift0 = subspace_distance(P0, fg["P_xyz"]) if (P0 is not None and fg["P_xyz"] is not None) else float("nan")
                ov_ra = subspace_overlap(fr["P_xyz"], fa["P_xyz"]) if (fr["rank"] == 3 and fa["rank"] == 3) else float("nan")

                row = {
                    "snap_id": snap_id,
                    "tau0": tau0,
                    "phase": phase,
                    "step": step,
                    "g_rank": fg["rank"],
                    "t2_frac": fg["t2_frac"],
                    "x2_frac": fg["x2_frac"],
                    "W2_frac": fg["W2_frac"],
                    "x2_over_im": fg["x2_over_im"],
                    "top3_eig_over_im": fg["top3_eig_over_im"],
                    "quat_closure_ratio": fg["quat_closure_ratio"],
                    "e3_v3_align": fg["e3_v3_align"],
                    "x2_over_Rp2": fg["x2_over_Rp2"],
                    "log_x2_frac": fg["log_x2_frac"],
                    "frame_drift_from_0": drift0,
                    "E_rot_in": ops["E_rot_in"],
                    "E_aniso_in": ops["E_aniso_in"],
                    "rot_rank": fr["rank"],
                    "rot_x2_over_im": fr["x2_over_im"],
                    "aniso_rank": fa["rank"],
                    "aniso_x2_over_im": fa["x2_over_im"],
                    "overlap_rot_aniso": ov_ra,
                    "deg_gap_12": fg["deg_gap_12"],
                    "deg_gap_23": fg["deg_gap_23"],
                }
                traj.append(row)
                csv_rows.append(row)

                x_rp_s = f"{fg['x2_over_Rp2']:7.4f}" if np.isfinite(fg["x2_over_Rp2"]) else "    inf"
                dr_s = f"{drift0:6.4f}" if np.isfinite(drift0) else "   nan"
                ov_s = f"{ov_ra:7.4f}" if np.isfinite(ov_ra) else "    nan"
                log(
                    f"  {step:4d} | {fg['rank']:2d} | {fg['t2_frac']:6.4f} |   {fg['x2_over_im']:8.5f} | "
                    f"{fg['top3_eig_over_im']:7.5f} | {fg['quat_closure_ratio']:6.4f} | {fg['e3_v3_align']:6.4f} | "
                    f"{x_rp_s} | {fg['log_x2_frac']:6.4f} | {dr_s} | "
                    f"{ops['E_aniso_in']:5.3f} |   {fr['x2_over_im']:7.5f} |   {fa['x2_over_im']:7.5f} | {ov_s}"
                )
            if step < MAX_STEPS:
                U, _ = step_tri(U)

        results_json["test2_trajectories"][snap_id] = traj

        # 白黒判定
        g2_ok = (
            results_json["test1_g2_invariance"][snap_id]["step_0"]["max_scalar_diff"] < 1e-11
            and results_json["test1_g2_invariance"][snap_id]["step_5"]["max_scalar_diff"] < 1e-11
        )
        ranks = [r["g_rank"] for r in traj]
        x2_ims = [r["x2_over_im"] for r in traj]
        q_clos = [r["quat_closure_ratio"] for r in traj]
        drifts = [r["frame_drift_from_0"] for r in traj if np.isfinite(r["frame_drift_from_0"])]

        all_rank3 = all(rk == 3 for rk in ranks)
        nontrivial_3d = all(x > 0.55 for x in x2_ims)  # 3/7 = 0.4286 から明確に乖離
        max_drift = max(drifts) if drifts else float("nan")
        min_x2_im = min(x2_ims)
        max_x2_im = max(x2_ims)
        mean_q = float(np.mean(q_clos))

        if not g2_ok:
            verdict = "FAIL_G2_LEAK"
        elif not all_rank3:
            verdict = "FAIL_ISOTROPIC_OR_DEGENERATE"
        elif not nontrivial_3d:
            verdict = "FAIL_NEAR_TRIVIAL_3_OF_7"
        else:
            verdict = "PASS_RELATIONAL_3AXES"

        results_json["test3_verdicts"][snap_id] = {
            "verdict": verdict,
            "g2_ok": g2_ok,
            "all_rank3": all_rank3,
            "x2_over_im_range": [min_x2_im, max_x2_im],
            "mean_quat_closure": mean_q,
            "max_frame_drift_0_to_40": max_drift,
        }

    # =========================================================================
    # [Test 3] 全6候補の白黒判定サマリ
    # =========================================================================
    log("\n" + "=" * 116)
    log("[Test 3] Step D1' 白黒判定サマリ（全6候補）")
    log("=" * 116)
    for snap_id, tau0, _, phase in SNAPSHOTS:
        v = results_json["test3_verdicts"][snap_id]
        dr_s = f"{v['max_frame_drift_0_to_40']:.4f}" if np.isfinite(v["max_frame_drift_0_to_40"]) else "nan"
        log(
            f"  {snap_id} (τ0={tau0:5d}, {phase:24s}): {v['verdict']:28s} | "
            f"G2_OK={str(v['g2_ok']):5s} | x²/im=[{v['x2_over_im_range'][0]:.4f}..{v['x2_over_im_range'][1]:.4f}] | "
            f"quat_clos={v['mean_quat_closure']:.4f} | max_drift(0..40)={dr_s}"
        )

    elapsed = time.time() - t0
    log(f"\n完了 (所要時間: {elapsed:.2f}s)")

    with open(OUT_TXT, "w", encoding="utf-8") as f:
        f.write("\n".join(lines) + "\n")

    with open(OUT_JSON, "w", encoding="utf-8") as f:
        json.dump(results_json, f, ensure_ascii=False, indent=2)

    if csv_rows:
        with open(OUT_CSV, "w", encoding="utf-8", newline="") as f:
            writer = csv.DictWriter(f, fieldnames=list(csv_rows[0].keys()))
            writer.writeheader()
            writer.writerows(csv_rows)

    print(f"\n出力保存先:\n  {OUT_TXT}\n  {OUT_JSON}\n  {OUT_CSV}")


if __name__ == "__main__":
    main()
