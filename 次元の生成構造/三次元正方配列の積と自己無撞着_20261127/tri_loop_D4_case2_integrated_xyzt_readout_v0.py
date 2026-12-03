#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
本丸 D・Step D4' 検証スクリプト v0（Case 2 無改変解凍状態・全6候補 統合 (x,y,z,t) 読出し最終テスト）：
Step D1'（G_2 共変な四元数 3 軸フレーム e1, e2, e3）と Step D2'（基準時計 rot vs 異方性時計 aniso）
を統合し、保存済み Case 2 解凍状態（S0..S5）の無改変・無追加 Tri(T) 反復（100 ステップ）の軌道から、
実際の (x, y, z, t) 座標・変位・速度・時間の遅れ（1/cosh φ との照合）・光円錐不変量 W^2 が
客観的に読めるかを最終判定する。

厳守事項：
- 初期値は results/tri_loop_n64_tau10000_case2_exact_states.npz のみ（種・プローブ・摂動ゼロ）。
- Tri 計算は無改変フル 64×64×64 の tri_prod_fast のみ。乱数ゼロ・圧縮ゼロ。
- 外部ステップ τ を物理時間 t に使わず、基準時計の累積位相 Θ_rot のみを時間座標候補とする。
"""

import csv
import json
import os
import time
import numpy as np

from bm_product_algebra_tables_v0 import make_mult_table
from tri_loop_large_crystal_v0 import tri_prod_fast
from tri_loop_D1_relational_axes_readout_v0 import oct_cross7
from tri_loop_D1_case2_thawed_relational_axes_v0 import (
    extract_covariant_operators,
    build_frame_from_sym8,
)
from tri_loop_D2_case2_thawed_clocks_and_W_v0 import (
    extract_sector_complex_tensors,
    complex_step_angle,
)


NPZ_PATH = "results/tri_loop_n64_tau10000_case2_exact_states.npz"
OUT_TXT = "results/tri_loop_D4_case2_integrated_xyzt_readout_v0.txt"
OUT_JSON = "results/tri_loop_D4_case2_integrated_xyzt_readout_v0.json"
OUT_CSV = "results/D4_case2_xyzt_trajectory_v0.csv"

SNAPSHOTS = [
    ("S0", 0, "U_tau0", "Layer1_supercooled"),
    ("S1", 100, "U_tau100", "Layer2_thaw_burst"),
    ("S2", 1000, "U_tau1000", "Layer3_dynamic_rank2"),
    ("S3", 5000, "U_tau5000", "Layer3_late_rank4_onset"),
    ("S4", 6541, "U_tau6541", "Layer4_transition"),
    ("S5", 10000, "U_tau10000", "Layer4_static_fixedpoint"),
]

N_STEPS = 100
REPORT_STEPS = [0, 10, 20, 40, 60, 80, 100]


def step_tri(U):
    P = tri_prod_fast(U)
    nrm = float(np.linalg.norm(P))
    if nrm < 1e-15:
        return np.zeros_like(U), 0.0
    return P / nrm, nrm


def project_3axes(H8, e1, e2, e3):
    """
    実対称 8×8 行列 H8 を関係 3 軸 (e1, e2, e3) へ射影したエネルギー (E0; E1, E2, E3) と
    残余 4 次元エネルギー E_W を返す。
    """
    tr = float(np.trace(H8))
    if tr < 1e-30:
        return 0.0, np.zeros(3), 0.0, 0.0
    E0 = float(H8[0, 0])
    H_im = H8[1:, 1:]
    E_xyz = np.array([
        float(e1 @ H_im @ e1),
        float(e2 @ H_im @ e2),
        float(e3 @ H_im @ e3),
    ], dtype=np.float64)
    E_W = max(0.0, float(np.trace(H_im) - np.sum(E_xyz)))
    return E0, E_xyz, E_W, tr


def project_complex_vec(M8, e1, e2, e3):
    """
    8×8 複素関係行列 M8 から、実軸–虚 3 軸結合ベクトル (M[0, e_a]) と
    虚 3 軸対角成分 (e_a^T M_im e_a) の絶対値・位相を抽出する。
    """
    M_im = M8[1:, 1:]
    v_0a = np.array([
        complex(M8[0, 1:] @ e1),
        complex(M8[0, 1:] @ e2),
        complex(M8[0, 1:] @ e3),
    ], dtype=np.complex128)
    v_aa = np.array([
        complex(e1 @ M_im @ e1),
        complex(e2 @ M_im @ e2),
        complex(e3 @ M_im @ e3),
    ], dtype=np.complex128)
    return v_0a, v_aa


def run_candidate(U0, snap_id, tau0, phase, O8, n_steps=N_STEPS):
    U = U0.copy()
    ops0 = extract_covariant_operators(U, O8)
    fr0 = build_frame_from_sym8(O8, ops0["G_out"])

    has_frame = (fr0["rank"] == 3)
    if has_frame:
        H_im0 = ops0["G_out"][1:, 1:]
        H_im0 = 0.5 * (H_im0 + H_im0.T)
        ev0, vec0 = np.linalg.eigh(H_im0)
        ord0 = np.argsort(ev0)[::-1]
        e1 = vec0[:, ord0[0]]
        e2 = vec0[:, ord0[1]]
        e3 = oct_cross7(O8, e1, e2)
        e3 = e3 / float(np.linalg.norm(e3))
    else:
        e1 = np.eye(7)[0]
        e2 = np.eye(7)[1]
        e3 = np.eye(7)[2]

    z_rot_prev, z_ani_prev, M_rot_prev, M_ani_prev = extract_sector_complex_tensors(U, O8)

    # 累積内部時計（外部 τ は使わない）
    theta_rot = 0.0
    theta_ani = 0.0
    # 設計書転換②による空間変位積分 x_int(t) = Σ (dΘ_rot * tanh(phi) * n_dir)
    # および関係 3 軸エネルギー重心位置ベクトル r_g(t) = (E1, E2, E3) / (E1+E2+E3)
    x_int_rot = np.zeros(3, dtype=np.float64)
    x_int_ani = np.zeros(3, dtype=np.float64)

    traj = []
    r_rot_hist = []
    r_ani_hist = []
    clock_ratio_win = []  # ステップ区間ごとの dΘ_ani / dΘ_rot

    win_dth_rot = 0.0
    win_dth_ani = 0.0

    for step in range(n_steps + 1):
        ops = extract_covariant_operators(U, O8)
        z_rot, z_ani, M_rot, M_ani = extract_sector_complex_tensors(U, O8)

        dth_r = 0.0
        dth_a = 0.0
        if step > 0:
            ar, _ = complex_step_angle(z_rot[0], z_rot_prev[0])
            aa, _ = complex_step_angle(z_ani[0], z_ani_prev[0])
            dth_r = abs(ar) if np.isfinite(ar) else 0.0
            dth_a = abs(aa) if np.isfinite(aa) else 0.0
            theta_rot += dth_r
            theta_ani += dth_a
            win_dth_rot += dth_r
            win_dth_ani += dth_a

        # 全体 G_out, rot, aniso の (E0; E1, E2, E3; E_W)
        g0, g_xyz, g_W, g_tr = project_3axes(ops["G_out"], e1, e2, e3)
        r0, r_xyz, r_W, r_tr = project_3axes(ops["H_rot"], e1, e2, e3)
        a0, a_xyz, a_W, a_tr = project_3axes(ops["H_aniso"], e1, e2, e3)

        # 正規化 3 軸位置（方向比率）
        r_dir_g = g_xyz / max(float(np.sum(g_xyz)), 1e-30)
        r_dir_a = a_xyz / max(float(np.sum(a_xyz)), 1e-30) if a_tr > 1e-24 else np.zeros(3)
        r_rot_hist.append(r_dir_g)
        r_ani_hist.append(r_dir_a)

        # 4D ミンコフスキー区間（エネルギー表現）: s^2 = E0 - (E1+E2+E3)
        s2_g = (g0 - float(np.sum(g_xyz))) / max(g_tr, 1e-30)
        s2_a = (a0 - float(np.sum(a_xyz))) / max(a_tr, 1e-30) if a_tr > 1e-24 else float("nan")

        # ラピディティ候補:
        #   (1) 3軸内異方性ラピディティ φ_3d = 0.5 * ln(max(E_xyz)/min(E_xyz))
        #   (2) 実軸 vs 3空間比 v_raw = sqrt(E_xyz / E0)（v<1 のみ arctanh、v>=1 は空間的/超光速）
        v_raw_g = float(np.sqrt(np.sum(g_xyz) / max(g0, 1e-30))) if g0 > 1e-30 else float("inf")
        v_raw_a = float(np.sqrt(np.sum(a_xyz) / max(a0, 1e-30))) if (a_tr > 1e-24 and a0 > 1e-30) else float("inf")

        # 3軸内での対数振幅差ベクトル（基準軸の幾何平均からのズレ）
        g_pos = np.maximum(g_xyz, 1e-30)
        phi_vec_g = 0.5 * (np.log(g_pos) - float(np.mean(np.log(g_pos))))
        phi_norm_g = float(np.linalg.norm(phi_vec_g))
        inv_cosh_g = float(1.0 / np.cosh(phi_norm_g))

        if a_tr > 1e-24 and np.sum(a_xyz) > 1e-24:
            a_pos = np.maximum(a_xyz, 1e-30)
            phi_vec_a = 0.5 * (np.log(a_pos) - float(np.mean(np.log(a_pos))))
            phi_norm_a = float(np.linalg.norm(phi_vec_a))
            inv_cosh_a = float(1.0 / np.cosh(phi_norm_a))
        else:
            phi_vec_a = np.zeros(3)
            phi_norm_a = float("nan")
            inv_cosh_a = float("nan")

        if step > 0:
            if phi_norm_g > 1e-12:
                x_int_rot += dth_r * np.tanh(phi_norm_g) * (phi_vec_g / phi_norm_g)
            if np.isfinite(phi_norm_a) and phi_norm_a > 1e-12:
                x_int_ani += dth_r * np.tanh(phi_norm_a) * (phi_vec_a / phi_norm_a)

        if step in REPORT_STEPS:
            win_ratio = (win_dth_ani / win_dth_rot) if win_dth_rot > 1e-9 else float("nan")
            cum_ratio = (theta_ani / theta_rot) if theta_rot > 1e-9 else float("nan")
            if step > 0 and np.isfinite(win_ratio):
                clock_ratio_win.append(win_ratio)
            traj.append({
                "snap_id": snap_id,
                "tau0": tau0,
                "phase": phase,
                "step": step,
                "has_frame": has_frame,
                "t_rot": theta_rot,
                "t_ani": theta_ani,
                "cum_clock_ratio": cum_ratio,
                "win_clock_ratio": win_ratio,
                "E_ani_in": ops["E_aniso_in"],
                "g_E0": g0,
                "g_E1": float(g_xyz[0]),
                "g_E2": float(g_xyz[1]),
                "g_E3": float(g_xyz[2]),
                "g_EW": g_W,
                "s2_g": s2_g,
                "v_raw_g": v_raw_g,
                "phi_norm_g": phi_norm_g,
                "inv_cosh_g": inv_cosh_g,
                "phi_norm_a": phi_norm_a,
                "inv_cosh_a": inv_cosh_a,
                "s2_a": s2_a,
                "x_int_rot_norm": float(np.linalg.norm(x_int_rot)),
                "x_int_ani_norm": float(np.linalg.norm(x_int_ani)),
                "r_dir_g": [float(x) for x in r_dir_g],
                "r_dir_a": [float(x) for x in r_dir_a],
            })
            win_dth_rot = 0.0
            win_dth_ani = 0.0

        z_rot_prev, z_ani_prev, M_rot_prev, M_ani_prev = z_rot, z_ani, M_rot, M_ani
        if step < n_steps:
            U, _ = step_tri(U)

    # 3軸方向ベクトルの運動量（0..100ステップ間の総変動）
    r_rot_arr = np.array(r_rot_hist)
    r_ani_arr = np.array(r_ani_hist)
    rot_pos_std = float(np.linalg.norm(np.std(r_rot_arr, axis=0)))
    ani_pos_std = float(np.linalg.norm(np.std(r_ani_arr, axis=0)))
    rot_pos_disp = float(np.linalg.norm(r_rot_arr[-1] - r_rot_arr[0]))
    ani_pos_disp = float(np.linalg.norm(r_ani_arr[-1] - r_ani_arr[0]))

    last = traj[-1]
    # 時間の遅れ（inv_cosh_a vs cum_clock_ratio）の差
    lorentz_gap = (
        abs(last["cum_clock_ratio"] - last["inv_cosh_a"])
        if (np.isfinite(last["cum_clock_ratio"]) and np.isfinite(last["inv_cosh_a"]))
        else float("nan")
    )

    # 最終白黒判定
    if not has_frame:
        verdict = "FAIL_NO_3D_FRAME"
    elif last["t_rot"] < 1e-4:
        verdict = "FAIL_STATIC_NO_TIME"
    elif rot_pos_std < 1e-6 and ani_pos_std < 1e-6:
        verdict = "PARTIAL_STATIC_POSITION_ONLY_CLOCKS"
    elif np.isfinite(lorentz_gap) and lorentz_gap < 0.05:
        verdict = "PASS_XYZT_AND_LORENTZ_MATCH"
    else:
        verdict = "PARTIAL_DYNAMIC_BUT_NO_LORENTZ_MATCH"

    return {
        "snap_id": snap_id,
        "tau0": tau0,
        "phase": phase,
        "verdict": verdict,
        "has_frame": has_frame,
        "t_rot_100": last["t_rot"],
        "t_ani_100": last["t_ani"],
        "cum_clock_ratio_100": last["cum_clock_ratio"],
        "win_clock_ratios": clock_ratio_win,
        "rot_pos_std": rot_pos_std,
        "rot_pos_disp": rot_pos_disp,
        "ani_pos_std": ani_pos_std,
        "ani_pos_disp": ani_pos_disp,
        "s2_g_end": last["s2_g"],
        "v_raw_g_end": last["v_raw_g"],
        "phi_norm_g_end": last["phi_norm_g"],
        "inv_cosh_g_end": last["inv_cosh_g"],
        "phi_norm_a_end": last["phi_norm_a"],
        "inv_cosh_a_end": last["inv_cosh_a"],
        "lorentz_gap": lorentz_gap,
        "E_ani_start": traj[0]["E_ani_in"],
        "E_ani_end": last["E_ani_in"],
        "trajectory": traj,
    }


def main():
    t0 = time.time()
    os.makedirs("results", exist_ok=True)

    if not os.path.exists(NPZ_PATH):
        raise FileNotFoundError(f"入力ファイルが見つかりません: {NPZ_PATH}")

    data = np.load(NPZ_PATH)
    O8 = np.array(make_mult_table(8), dtype=np.float64)

    lines = []

    def log(s=""):
        print(s, flush=True)
        lines.append(s)

    log("=" * 126)
    log(f"本丸 D・Step D4' 検証 v0：Case 2 無改変解凍状態（全6候補）統合 (x,y,z,t) 軌道読出し・最終判定")
    log(f"入力: {NPZ_PATH} | 反復: 無改変フル 64^3 tri_prod_fast (0..{N_STEPS} ステップ) | 乱数・摂動・種追加ゼロ")
    log("=" * 126)

    all_res = []
    csv_rows = []

    for snap_id, tau0, key, phase in SNAPSHOTS:
        res = run_candidate(data[key], snap_id, tau0, phase, O8, n_steps=N_STEPS)
        all_res.append(res)

        def f4(v):
            return f"{v:7.4f}" if np.isfinite(v) else "    nan"

        log(f"\n=== {snap_id} (τ0={tau0}, {phase}) -> 判定: {res['verdict']} ===")
        log(
            f"  [位置変動 0..100歩] rot側 3軸方向 std={res['rot_pos_std']:.3e}, disp={res['rot_pos_disp']:.3e} | "
            f"aniso側 3軸方向 std={res['ani_pos_std']:.3e}, disp={res['ani_pos_disp']:.3e}"
        )
        log(
            f"  [光円錐・ローレンツ照合] s²_g(t²-x²)={res['s2_g_end']:+.5f} (v_raw={res['v_raw_g_end']:.4f}) | "
            f"t_ani/t_rot={f4(res['cum_clock_ratio_100'])} vs 1/cosh(φ_ani)={f4(res['inv_cosh_a_end'])} "
            f"(差={f4(res['lorentz_gap'])}) | E_ani: {res['E_ani_start']:.3e}->{res['E_ani_end']:.3e}"
        )
        log(
            "  step |   t_rot |   t_ani | cum_rat | win_rat |   E_ani   | g_E0   | g_E1   | g_E2   | g_E3   | g_EW   | s2_g    | 1/ch(φa)"
        )
        for tr in res["trajectory"]:
            log(
                f"  {tr['step']:4d} | {tr['t_rot']:7.2f} | {tr['t_ani']:7.2f} | {f4(tr['cum_clock_ratio'])} | "
                f"{f4(tr['win_clock_ratio'])} | {tr['E_ani_in']:9.2e} | {tr['g_E0']:.4f} | {tr['g_E1']:.4f} | "
                f"{tr['g_E2']:.4f} | {tr['g_E3']:.4f} | {tr['g_EW']:.4f} | {tr['s2_g']:+7.4f} | {f4(tr['inv_cosh_a'])}"
            )
            csv_rows.append({
                k: (str(v) if isinstance(v, list) else v) for k, v in tr.items()
            })

    log("\n" + "=" * 126)
    log("[最終総括表] Step D4' 全6候補 (0..100 ステップ) 白黒判定")
    log("=" * 126)
    log("  ID |   τ0  | 判定                                | t_rot   | t_ani/t_rot | rot_std   | ani_std   | s²_g     | 1/ch(φa)")
    for r in all_res:
        def f4(v):
            return f"{v:7.4f}" if np.isfinite(v) else "    nan"
        log(
            f"  {r['snap_id']} | {r['tau0']:5d} | {r['verdict']:35s} | {r['t_rot_100']:7.2f} | "
            f"    {f4(r['cum_clock_ratio_100'])} | {r['rot_pos_std']:9.2e} | {r['ani_pos_std']:9.2e} | "
            f"{r['s2_g_end']:+8.4f} |  {f4(r['inv_cosh_a_end'])}"
        )

    elapsed = time.time() - t0
    log(f"\n完了 (所要時間: {elapsed:.2f}s)")

    with open(OUT_TXT, "w", encoding="utf-8") as f:
        f.write("\n".join(lines) + "\n")

    with open(OUT_JSON, "w", encoding="utf-8") as f:
        json.dump({"input_npz": NPZ_PATH, "n_steps": N_STEPS, "results": all_res}, f, ensure_ascii=False, indent=2)

    if csv_rows:
        with open(OUT_CSV, "w", encoding="utf-8", newline="") as f:
            writer = csv.DictWriter(f, fieldnames=list(csv_rows[0].keys()))
            writer.writeheader()
            writer.writerows(csv_rows)

    print(f"\n出力保存先:\n  {OUT_TXT}\n  {OUT_JSON}\n  {OUT_CSV}")


if __name__ == "__main__":
    main()
