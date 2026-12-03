#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
本丸 D・Step D2' 検証スクリプト v0（Case 2 無改変解凍状態・全6候補テスト）：
旧 D2・D4 で NG（FAIL）だった「全モード完全位相同期（ΔΘ_B / ΔΘ_A = 1.000000）」が、
保存済み Case 2 解凍状態の無改変・無追加 Tri(T) 反復の中で破れるか（脱同期・複数時計）、
および不変量 W が動力学的に分離されるかを全6候補で徹底検証する。

厳守事項：
- 初期値は results/tri_loop_n64_tau10000_case2_exact_states.npz のみ（種・プローブ・摂動ゼロ）。
- Tri 計算は無改変フル 64×64×64 の tri_prod_fast のみ。乱数ゼロ・圧縮ゼロ。
- 外部ステップ τ を物理時間 t に使わず、内部位相進み ΔΘ の比・相対位相差 δθ のドリフトのみで判定。

4 つの独立な時計軸で 100% 監査：
  [Axis A] 内側パウリ分解セクター間：rot(b=0) vs rot(b=1)、および rot vs aniso（スピン2異方性）
  [Axis B] 外側 G_2 不変空間セクター間：実軸 (A=0) vs 関係 3 空間 (P_xyz) vs 残余 4 次元 (P_W)
  [Axis C] 全非ゼロ外側ブロック (A,C,B) 個別の局所複素時計 dθ_{ACB}(τ) の分布（脱同期の 100% 網羅監査）
  [Axis D] 不変量 W^2 および実効ラピディティ φ_eff の保存・分離性
"""

import csv
import json
import os
import time
import numpy as np

from bm_product_algebra_tables_v0 import make_mult_table
from tri_loop_large_crystal_v0 import tri_prod_fast
from tri_loop_D1_case2_thawed_relational_axes_v0 import (
    extract_covariant_operators,
    build_frame_from_sym8,
)


NPZ_PATH = "results/tri_loop_n64_tau10000_case2_exact_states.npz"
OUT_TXT = "results/tri_loop_D2_case2_thawed_clocks_and_W_v0.txt"
OUT_JSON = "results/tri_loop_D2_case2_thawed_clocks_and_W_v0.json"
OUT_CSV = "results/D2_case2_clock_summary_v0.csv"

SNAPSHOTS = [
    ("S0", 0, "U_tau0", "Layer1_supercooled"),
    ("S1", 100, "U_tau100", "Layer2_thaw_burst"),
    ("S2", 1000, "U_tau1000", "Layer3_dynamic_rank2"),
    ("S3", 5000, "U_tau5000", "Layer3_late_rank4_onset"),
    ("S4", 6541, "U_tau6541", "Layer4_transition"),
    ("S5", 10000, "U_tau10000", "Layer4_static_fixedpoint"),
]

N_STEPS = 60


def wrap(x):
    return float((x + np.pi) % (2.0 * np.pi) - np.pi)


def step_tri(U):
    P = tri_prod_fast(U)
    nrm = float(np.linalg.norm(P))
    if nrm < 1e-15:
        return np.zeros_like(U), 0.0
    return P / nrm, nrm


def extract_sector_complex_tensors(U, O8):
    """
    内側 (a,c in {4,5}, b in {0,1}) の 2×2 ブロックをパウリ分解し、
    複素テンソル z_rot[b](A,C,B), z_aniso[b](A,C,B) と
    G_2 共変な 8×8 複素関係行列 M_rot[b], M_aniso[b] を返す。
    """
    U6 = U.reshape(8, 8, 8, 8, 8, 8)
    z_rot = {}
    z_ani = {}
    M_rot = {}
    M_ani = {}
    for b in (0, 1):
        m00 = U6[:, 4, :, b, :, 4]
        m01 = U6[:, 4, :, b, :, 5]
        m10 = U6[:, 5, :, b, :, 4]
        m11 = U6[:, 5, :, b, :, 5]

        zr = 0.5 * (m00 + m11) + 1j * 0.5 * (m10 - m01)
        za = 0.5 * (m00 - m11) + 1j * 0.5 * (m01 + m10)
        z_rot[b] = zr
        z_ani[b] = za
        M_rot[b] = np.einsum("ADB,ACB->CD", O8, zr) / 8.0
        M_ani[b] = np.einsum("ADB,ACB->CD", O8, za) / 8.0
    return z_rot, z_ani, M_rot, M_ani


def complex_step_angle(cur, prev, thr=1e-24):
    """複素配列 cur, prev 間の全体位相進み arg(<cur, prev>) = arg(sum(cur * conj(prev)))"""
    n1 = float(np.sum(np.abs(cur) ** 2))
    n2 = float(np.sum(np.abs(prev) ** 2))
    if n1 < thr or n2 < thr:
        return float("nan"), 0.0
    ip = np.sum(cur * np.conj(prev))
    coh = float(abs(ip) / np.sqrt(n1 * n2))
    if abs(ip) < thr:
        return float("nan"), coh
    return float(np.angle(ip)), coh


def analyze_candidate(U0, snap_id, tau0, phase, O8, n_steps=N_STEPS):
    U = U0.copy()

    # 初期の G_2 不変関係 3 軸フレーム（S0 は等方で rank=0）
    ops0 = extract_covariant_operators(U, O8)
    fr0 = build_frame_from_sym8(O8, ops0["G_out"])
    P_xyz = fr0["P_xyz"]  # 7x7 or None
    P_W = (np.eye(7) - P_xyz) if P_xyz is not None else None

    z_rot_prev, z_ani_prev, M_rot_prev, M_ani_prev = extract_sector_complex_tensors(U, O8)

    # 累積位相・ステップ角履歴
    dth_rot0 = []
    dth_rot1 = []
    dth_ani0 = []
    dth_ani1 = []
    dth_real0 = []
    dth_xyz = []
    dth_W = []

    coh_rot0 = []
    coh_ani0 = []

    # 相対位相差の直接追跡（2π 折り返しなし）
    rel_b0_b1 = []
    rel_rot_ani = []
    rel_real_xyz = []

    # 全ブロック (A,C,B) 局所時計のステップ間広がり
    block_std_rot0 = []
    block_spread_rot0 = []
    block_n_alive = []

    # 不変量 W・エネルギー追跡
    E_ani_hist = []
    t2_hist = []
    x2_hist = []
    W2_hist = []
    nrm_hist = []

    def record_static(U_cur, M_rot, M_ani):
        ops = extract_covariant_operators(U_cur, O8)
        E_ani_hist.append(ops["E_aniso_in"])
        G_out = ops["G_out"]
        t2_hist.append(float(G_out[0, 0]))
        if P_xyz is not None:
            G_im = G_out[1:, 1:]
            x2_hist.append(float(np.trace(P_xyz @ G_im)))
            W2_hist.append(float(np.trace(P_W @ G_im)))
        else:
            x2_hist.append(0.0)
            W2_hist.append(float(np.trace(G_out[1:, 1:])))

        # 相対位相差
        ip_01 = np.sum(M_rot[1] * np.conj(M_rot[0]))
        rel_b0_b1.append(float(np.angle(ip_01)) if abs(ip_01) > 1e-24 else float("nan"))
        ip_ra = np.sum(M_ani[0] * np.conj(M_rot[0]))
        rel_rot_ani.append(float(np.angle(ip_ra)) if abs(ip_ra) > 1e-24 else float("nan"))
        if P_xyz is not None:
            # 実軸成分 M_rot[0][0,0] vs 3空間トレース的な代表（ここでは実軸と3空間の複素内積は直交なので
            # 各々の1ステップ進み差を直接比較し、ここでは |M[0,0]| と Tr(P_xyz M_im) は直接比較しない）
            pass

    record_static(U, M_rot_prev, M_ani_prev)

    for t in range(1, n_steps + 1):
        U_next, nrm = step_tri(U)
        nrm_hist.append(nrm)
        z_rot, z_ani, M_rot, M_ani = extract_sector_complex_tensors(U_next, O8)

        # Axis A: 内側パウリセクター間（z テンソル直接内積で 100% 情報保持）
        a_r0, c_r0 = complex_step_angle(z_rot[0], z_rot_prev[0])
        a_r1, _ = complex_step_angle(z_rot[1], z_rot_prev[1])
        a_a0, c_a0 = complex_step_angle(z_ani[0], z_ani_prev[0])
        a_a1, _ = complex_step_angle(z_ani[1], z_ani_prev[1])

        dth_rot0.append(a_r0)
        dth_rot1.append(a_r1)
        dth_ani0.append(a_a0)
        dth_ani1.append(a_a1)
        coh_rot0.append(c_r0)
        coh_ani0.append(c_a0)

        # Axis B: 外側空間セクター間（M_rot[0] を実軸・P_xyz・P_W に分解）
        a_real, _ = complex_step_angle(M_rot[0][0:1, 0:1], M_rot_prev[0][0:1, 0:1])
        dth_real0.append(a_real)
        if P_xyz is not None:
            M_xyz_cur = P_xyz @ M_rot[0][1:, 1:] @ P_xyz
            M_xyz_prv = P_xyz @ M_rot_prev[0][1:, 1:] @ P_xyz
            M_W_cur = P_W @ M_rot[0][1:, 1:] @ P_W
            M_W_prv = P_W @ M_rot_prev[0][1:, 1:] @ P_W
            a_xyz, _ = complex_step_angle(M_xyz_cur, M_xyz_prv)
            a_W, _ = complex_step_angle(M_W_cur, M_W_prv)
        else:
            a_xyz, a_W = float("nan"), float("nan")
        dth_xyz.append(a_xyz)
        dth_W.append(a_W)

        # Axis C: 全非ゼロ外側ブロック (A,C,B) 個別の局所複素時計分布
        amp_cur = np.abs(z_rot[0])
        amp_prv = np.abs(z_rot_prev[0])
        alive = (amp_cur > 1e-5) & (amp_prv > 1e-5)
        n_al = int(np.sum(alive))
        block_n_alive.append(n_al)
        if n_al >= 2:
            # 各ブロックの 1 ステップ位相進み
            ratios = z_rot[0][alive] * np.conj(z_rot_prev[0][alive])
            angs = np.angle(ratios)
            # 円周平均からのズレ（2π 折り返し回避）
            mean_ang = float(np.angle(np.sum(ratios)))
            diffs = np.array([wrap(float(a) - mean_ang) for a in angs], dtype=np.float64)
            # エネルギー重み付き標準偏差と最大幅
            w = np.abs(ratios)
            w_std = float(np.sqrt(np.sum(w * (diffs ** 2)) / max(np.sum(w), 1e-30)))
            max_sp = float(np.max(np.abs(diffs)))
            block_std_rot0.append(w_std)
            block_spread_rot0.append(max_sp)
        else:
            block_std_rot0.append(0.0)
            block_spread_rot0.append(0.0)

        record_static(U_next, M_rot, M_ani)
        U = U_next
        z_rot_prev, z_ani_prev, M_rot_prev, M_ani_prev = z_rot, z_ani, M_rot, M_ani

    # 統計集計（後半 40 ステップ t=20..60 と全 60 ステップの両方）
    def safe_sum_abs(arr):
        vals = [abs(x) for x in arr if np.isfinite(x)]
        return float(np.sum(vals)) if vals else float("nan")

    def safe_mean(arr):
        vals = [x for x in arr if np.isfinite(x)]
        return float(np.mean(vals)) if vals else float("nan")

    def safe_max(arr):
        vals = [x for x in arr if np.isfinite(x)]
        return float(np.max(vals)) if vals else float("nan")

    def phase_diff_stats(arr_a, arr_b):
        diffs = [abs(wrap(a - b)) for a, b in zip(arr_a, arr_b) if np.isfinite(a) and np.isfinite(b)]
        if not diffs:
            return float("nan"), float("nan")
        return float(np.mean(diffs)), float(np.max(diffs))

    Th_r0 = safe_sum_abs(dth_rot0)
    Th_r1 = safe_sum_abs(dth_rot1)
    Th_a0 = safe_sum_abs(dth_ani0)
    Th_real = safe_sum_abs(dth_real0)
    Th_xyz = safe_sum_abs(dth_xyz)
    Th_W = safe_sum_abs(dth_W)

    def ratio(num, den):
        if not (np.isfinite(num) and np.isfinite(den)) or abs(den) < 1e-12:
            return float("nan")
        return float(num / den)

    # 1ステップごとの角速度差（2π 折り返しなし）
    diff_r1_r0_mean, diff_r1_r0_max = phase_diff_stats(dth_rot1, dth_rot0)
    diff_a0_r0_mean, diff_a0_r0_max = phase_diff_stats(dth_ani0, dth_rot0)
    diff_xyz_real_mean, diff_xyz_real_max = phase_diff_stats(dth_xyz, dth_real0)
    diff_W_xyz_mean, diff_W_xyz_max = phase_diff_stats(dth_W, dth_xyz)

    # 相対位相差の総ドリフト
    def drift_unwrap(arr):
        vals = [x for x in arr if np.isfinite(x)]
        if len(vals) < 2:
            return float("nan")
        unw = np.unwrap(vals)
        return float(unw[-1] - unw[0])

    # 白黒判定
    mean_blk_std = safe_mean(block_std_rot0)
    max_blk_spread = safe_max(block_spread_rot0)
    clock_active = np.isfinite(Th_r0) and Th_r0 > 1e-4

    # 脱同期が起きているか（いずれかの軸で明確な角速度差 > 1e-3 rad/step があるか）
    desync_signals = []
    if np.isfinite(diff_r1_r0_mean) and diff_r1_r0_mean > 1e-3:
        desync_signals.append(f"b1_vs_b0({diff_r1_r0_mean:.4f})")
    if np.isfinite(diff_a0_r0_mean) and diff_a0_r0_mean > 1e-3:
        desync_signals.append(f"aniso_vs_rot({diff_a0_r0_mean:.4f})")
    if np.isfinite(diff_xyz_real_mean) and diff_xyz_real_mean > 1e-3:
        desync_signals.append(f"xyz_vs_real({diff_xyz_real_mean:.4f})")
    if np.isfinite(diff_W_xyz_mean) and diff_W_xyz_mean > 1e-3:
        desync_signals.append(f"W_vs_xyz({diff_W_xyz_mean:.4f})")
    if np.isfinite(mean_blk_std) and mean_blk_std > 1e-3:
        desync_signals.append(f"local_blocks_std({mean_blk_std:.4f})")

    if not clock_active:
        verdict = "STATIC_NO_CLOCK"
    elif desync_signals:
        verdict = "PASS_DESYNC_DETECTED"
    else:
        verdict = "FAIL_GLOBAL_PHASE_LOCK"

    return {
        "snap_id": snap_id,
        "tau0": tau0,
        "phase": phase,
        "verdict": verdict,
        "desync_signals": desync_signals,
        "Th_rot0": Th_r0,
        "Th_rot1": Th_r1,
        "Th_ani0": Th_a0,
        "Th_real": Th_real,
        "Th_xyz": Th_xyz,
        "Th_W": Th_W,
        "ratio_r1_over_r0": ratio(Th_r1, Th_r0),
        "ratio_ani_over_rot": ratio(Th_a0, Th_r0),
        "ratio_xyz_over_real": ratio(Th_xyz, Th_real),
        "ratio_W_over_xyz": ratio(Th_W, Th_xyz),
        "step_diff_r1_r0_mean": diff_r1_r0_mean,
        "step_diff_ani_rot_mean": diff_a0_r0_mean,
        "step_diff_xyz_real_mean": diff_xyz_real_mean,
        "step_diff_W_xyz_mean": diff_W_xyz_mean,
        "coh_rot0_mean": safe_mean(coh_rot0),
        "coh_ani0_mean": safe_mean(coh_ani0),
        "rel_b0_b1_drift": drift_unwrap(rel_b0_b1),
        "rel_rot_ani_drift": drift_unwrap(rel_rot_ani),
        "block_n_alive_mean": safe_mean(block_n_alive),
        "block_std_rot0_mean": mean_blk_std,
        "block_spread_rot0_max": max_blk_spread,
        "E_ani_start": float(E_ani_hist[0]),
        "E_ani_end": float(E_ani_hist[-1]),
        "t2_mean": float(np.mean(t2_hist)),
        "t2_std": float(np.std(t2_hist)),
        "x2_mean": float(np.mean(x2_hist)),
        "x2_std": float(np.std(x2_hist)),
        "W2_mean": float(np.mean(W2_hist)),
        "W2_std": float(np.std(W2_hist)),
        "nrm_start": float(nrm_hist[0]),
        "nrm_end": float(nrm_hist[-1]),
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

    log("=" * 124)
    log(f"本丸 D・Step D2' 検証 v0：Case 2 無改変解凍状態（全6候補）の内部時計脱同期・時計遅れ・不変量 W 分離テスト")
    log(f"入力: {NPZ_PATH} | 反復: 無改変フル 64^3 tri_prod_fast ({N_STEPS} ステップ) | 乱数・摂動・種追加ゼロ")
    log("=" * 124)

    all_res = []
    for snap_id, tau0, key, phase in SNAPSHOTS:
        res = analyze_candidate(data[key], snap_id, tau0, phase, O8, n_steps=N_STEPS)
        all_res.append(res)

        def fmt(v, w=8, p=5):
            return f"{v:{w}.{p}f}" if np.isfinite(v) else " " * (w - 3) + "nan"

        log(f"\n### {snap_id} (τ0={tau0}, {phase}) -> 判定: {res['verdict']}")
        log(f"  検出された脱同期シグナル: {res['desync_signals'] if res['desync_signals'] else 'なし（完全位相同期）'}")
        log(
            f"  [Axis A 内側セクター] Σ|dΘ|: rot0={fmt(res['Th_rot0'],7,3)}, rot1={fmt(res['Th_rot1'],7,3)}, "
            f"ani0={fmt(res['Th_ani0'],7,3)} | 比: r1/r0={fmt(res['ratio_r1_over_r0'],8,5)}, "
            f"ani/rot={fmt(res['ratio_ani_over_rot'],8,5)}"
        )
        log(
            f"    1歩角速度差 mean|Δω|: |r1-r0|={fmt(res['step_diff_r1_r0_mean'],8,5)}, "
            f"|ani-rot|={fmt(res['step_diff_ani_rot_mean'],8,5)} | "
            f"相対位相ドリフト: δθ(b0,b1)={fmt(res['rel_b0_b1_drift'],7,4)}, δθ(rot,ani)={fmt(res['rel_rot_ani_drift'],7,4)}"
        )
        log(
            f"  [Axis B 外側空間]     Σ|dΘ|: real={fmt(res['Th_real'],7,3)}, xyz={fmt(res['Th_xyz'],7,3)}, "
            f"W={fmt(res['Th_W'],7,3)} | 比: xyz/real={fmt(res['ratio_xyz_over_real'],8,5)}, "
            f"W/xyz={fmt(res['ratio_W_over_xyz'],8,5)}"
        )
        log(
            f"    1歩角速度差 mean|Δω|: |xyz-real|={fmt(res['step_diff_xyz_real_mean'],8,5)}, "
            f"|W-xyz|={fmt(res['step_diff_W_xyz_mean'],8,5)} | コヒーレンス: rot0={fmt(res['coh_rot0_mean'],6,4)}, ani0={fmt(res['coh_ani0_mean'],6,4)}"
        )
        log(
            f"  [Axis C 全ブロック局所時計] 生存ブロック平均={res['block_n_alive_mean']:.1f}個 | "
            f"重み付std(dθ)={fmt(res['block_std_rot0_mean'],8,5)} rad/step, "
            f"最大広がり={fmt(res['block_spread_rot0_max'],8,5)} rad/step"
        )
        log(
            f"  [Axis D 不変量 W と振幅] E_ani: {res['E_ani_start']:.6f}->{res['E_ani_end']:.6f} | "
            f"t²={res['t2_mean']:.5f}±{res['t2_std']:.2e}, x²={res['x2_mean']:.5f}±{res['x2_std']:.2e}, "
            f"W²={res['W2_mean']:.5f}±{res['W2_std']:.2e} | ||P||: {res['nrm_start']:.6f}->{res['nrm_end']:.6f}"
        )

    log("\n" + "=" * 124)
    log("[総括表] Step D2' 全6候補 白黒判定サマリ")
    log("=" * 124)
    log("  ID |   τ0  | 判定                    | r1/r0    | ani/rot  | xyz/real | W/xyz    | blk_std  | W²(mean±std)")
    for r in all_res:
        def f5(v):
            return f"{v:8.5f}" if np.isfinite(v) else "     nan"
        log(
            f"  {r['snap_id']} | {r['tau0']:5d} | {r['verdict']:23s} | {f5(r['ratio_r1_over_r0'])} | "
            f"{f5(r['ratio_ani_over_rot'])} | {f5(r['ratio_xyz_over_real'])} | {f5(r['ratio_W_over_xyz'])} | "
            f"{f5(r['block_std_rot0_mean'])} | {r['W2_mean']:.5f}±{r['W2_std']:.1e}"
        )

    elapsed = time.time() - t0
    log(f"\n完了 (所要時間: {elapsed:.2f}s)")

    with open(OUT_TXT, "w", encoding="utf-8") as f:
        f.write("\n".join(lines) + "\n")

    with open(OUT_JSON, "w", encoding="utf-8") as f:
        json.dump({"input_npz": NPZ_PATH, "n_steps": N_STEPS, "results": all_res}, f, ensure_ascii=False, indent=2)

    with open(OUT_CSV, "w", encoding="utf-8", newline="") as f:
        fieldnames = [k for k in all_res[0].keys() if k != "desync_signals"] + ["desync_signals"]
        writer = csv.DictWriter(f, fieldnames=fieldnames)
        writer.writeheader()
        for r in all_res:
            row = {k: v for k, v in r.items() if k != "desync_signals"}
            row["desync_signals"] = ";".join(r["desync_signals"])
            writer.writerow(row)

    print(f"\n出力保存先:\n  {OUT_TXT}\n  {OUT_JSON}\n  {OUT_CSV}")


if __name__ == "__main__":
    main()
