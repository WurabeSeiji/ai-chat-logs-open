#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Case 2 解凍状態（S2: τ0=1000, S3: τ0=5000）の空き直交 j チャネル（b ∈ {2,3}, {4,5}, {6,7}）への
2次・3次・4次倍音注入テストスクリプト v0（案1：64D 無改変フル tri_prod_fast）：

目的：
- すでに時空の器（D1': 四元数閉包 3 軸 97.48%）と基準時計（D2'）を持つ解凍状態 S2 / S3 に対し、
  空いている直交 j チャネル 3 ペア（b=2..3, 4..5, 6..7）へ 2次・3次・4次倍音を配置したとき、
  1. 系が壊れず（四元数 3 軸と ||P|| が保たれ）各倍音スロットが勝者総取りを起こさず共存するか、
  2. 各スロットの位相進み（時計比 ΔΘ_n / ΔΘ_1）がどう振る舞うか、
  3. 複数スロットを重ね合わせた合成波束に局在（幅 ~ 1/N）とピーク移動が生じるか
  を客観的に検証する。

厳守事項：
- ベース状態は results/tri_loop_n64_tau10000_case2_exact_states.npz の U_tau1000 (S2), U_tau5000 (S3) のみ。
- Tri 計算は無改変フル 64×64×64 の tri_prod_fast のみ。乱数ゼロ・圧縮ゼロ。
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
from tri_loop_D2_case2_thawed_clocks_and_W_v0 import complex_step_angle


NPZ_PATH = "results/tri_loop_n64_tau10000_case2_exact_states.npz"
OUT_TXT = "results/tri_loop_case2_harmonic_channel_injection_v0.txt"
OUT_JSON = "results/tri_loop_case2_harmonic_channel_injection_v0.json"
OUT_CSV = "results/case2_harmonic_injection_summary_v0.csv"

N_STEPS = 60


def step_tri(U):
    P = tri_prod_fast(U)
    nrm = float(np.linalg.norm(P))
    if nrm < 1e-15:
        return np.zeros_like(U), 0.0
    return P / nrm, nrm


def rotate_inner_45(U_base, phi):
    """
    64D 配列 U_base の内側 i 軸 {4, 5} 平面に 2×2 回転行列 R(phi) を適用する。
    """
    U6 = U_base.reshape(8, 8, 8, 8, 8, 8).copy()
    c, s = float(np.cos(phi)), float(np.sin(phi))
    u4 = U6[:, 4, :, :, :, :].copy()
    u5 = U6[:, 5, :, :, :, :].copy()
    U6[:, 4, :, :, :, :] = c * u4 - s * u5
    U6[:, 5, :, :, :, :] = s * u4 + c * u5
    return U6.reshape(64, 64, 64)


def build_injected_state(U_base, slot_specs, outer_mod=None, O8=None):
    """
    U_base (b ∈ {0,1} に背景が存在) の空き直交 j チャネル (slot 2: b∈{2,3}, slot 3: b∈{4,5}, slot 4: b∈{6,7})
    へ倍音成分を配置する。
      slot_specs: list of (slot_idx in {2,3,4}, amp_eps, phase_phi, outer_axis_mode)
    """
    U6 = U_base.reshape(8, 8, 8, 8, 8, 8).copy()
    base_slice = U6[:, :, :, 0:2, :, :].copy()  # (8, 8, 8, 2, 8, 8)

    for slot_idx, eps, phi, mode in slot_specs:
        if eps <= 0.0:
            continue
        b0 = 2 * (slot_idx - 1)  # slot 2 -> 2, slot 3 -> 4, slot 4 -> 6
        # 内側 {4,5} 位相回転
        cand = rotate_inner_45(U_base, phi).reshape(8, 8, 8, 8, 8, 8)[:, :, :, 0:2, :, :]

        if mode == "same_outer":
            # 基本波と同じ外側骨格
            pass
        elif mode == "outer_conj_ik":
            # 外側 i <-> k 転置（反対称側を反転：異符号モード）
            cand = np.transpose(cand, (4, 1, 2, 3, 0, 5))
        elif mode == "outer_axis_weight":
            # 外側 C 軸に (1 + 0.3 * cos(n * pi * C / 4)) の空間倍音重みを付与
            wC = np.array([1.0 + 0.3 * np.cos(slot_idx * np.pi * c / 4.0) for c in range(8)], dtype=np.float64)
            cand = cand * wC[None, None, :, None, None, None]
            # ノルムを base_slice と揃える
            cn = float(np.linalg.norm(cand))
            bn = float(np.linalg.norm(base_slice))
            if cn > 1e-15:
                cand = cand * (bn / cn)
        else:
            raise ValueError(f"Unknown mode: {mode}")

        U6[:, :, :, b0:b0 + 2, :, :] += eps * cand

    U_out = U6.reshape(64, 64, 64)
    return U_out / float(np.linalg.norm(U_out))


def extract_slot_complex(U):
    """4 つの j スロット (slot 1..4: b ∈ {0,1}, {2,3}, {4,5}, {6,7}) のエネルギーと複素 rot/aniso を抽出。"""
    U6 = U.reshape(8, 8, 8, 8, 8, 8)
    energies = []
    z_rots = []
    z_anis = []
    for s in range(4):
        b0 = 2 * s
        sub = U6[:, :, :, b0:b0 + 2, :, :]
        energies.append(float(np.sum(sub * sub)))
        # 代表チャネル b0 の {4,5} パウリ分解
        m00 = U6[:, 4, :, b0, :, 4]
        m01 = U6[:, 4, :, b0, :, 5]
        m10 = U6[:, 5, :, b0, :, 4]
        m11 = U6[:, 5, :, b0, :, 5]
        zr = 0.5 * (m00 + m11) + 1j * 0.5 * (m10 - m01)
        za = 0.5 * (m00 - m11) + 1j * 0.5 * (m01 + m10)
        z_rots.append(zr)
        z_anis.append(za)
    # 意図した a,c in {4,5} 以外の外部漏れ
    mask_45 = np.zeros(8, dtype=bool)
    mask_45[4:6] = True
    in_45 = float(np.sum(U6[:, 4:6, :, :, :, 4:6] ** 2))
    leak_out45 = max(0.0, float(np.sum(U * U)) - in_45)
    return energies, z_rots, z_anis, leak_out45


def evaluate_wavepacket_localization(energies, rel_phases):
    """
    4 つのスロットの振幅 sqrt(E_n) と相対位相 rel_phases[n] を、
    フーリエ倍音列 Ψ(θ) = Σ_{n=1}^4 sqrt(E_n) exp(i (n*θ + rel_phases[n])) として合成したときの
    局在幅（FWHM / 2π; 一様=1.0, 4倍音理想=約0.22〜0.25）とピーク位置 θ_peak を算出する。
    """
    grid = np.linspace(0.0, 2.0 * np.pi, 720, endpoint=False)
    psi = np.zeros_like(grid, dtype=np.complex128)
    for idx, (e, ph) in enumerate(zip(energies, rel_phases), start=1):
        if e > 1e-18 and np.isfinite(ph):
            psi += np.sqrt(e) * np.exp(1j * (idx * grid + ph))
    intens = np.abs(psi) ** 2
    imax = float(np.max(intens))
    imean = float(np.mean(intens))
    if imax < 1e-30:
        return 1.0, 1.0, 0.0
    fwhm_frac = float(np.mean(intens >= 0.5 * imax))
    peak_to_mean = imax / max(imean, 1e-30)
    peak_theta = float(grid[int(np.argmax(intens))])
    return fwhm_frac, peak_to_mean, peak_theta


def run_case(label, U0, O8, n_steps=N_STEPS):
    U = U0.copy()
    e_init, zr_prev, za_prev, leak0 = extract_slot_complex(U)

    # 基準フレーム（step 0）
    ops0 = extract_covariant_operators(U, O8)
    fr0 = build_frame_from_sym8(O8, ops0["G_out"])

    cum_dth = [0.0, 0.0, 0.0, 0.0]
    nrm_hist = []
    peak_thetas = []
    e_last = e_init
    leak_max = leak0

    for t in range(1, n_steps + 1):
        U, nrm = step_tri(U)
        nrm_hist.append(nrm)
        e_cur, zr_cur, za_cur, leak = extract_slot_complex(U)
        leak_max = max(leak_max, leak)
        e_last = e_cur

        rel_phases = [0.0]
        for s in range(4):
            ang, _ = complex_step_angle(zr_cur[s], zr_prev[s])
            if np.isfinite(ang):
                cum_dth[s] += abs(ang)
            if s > 0:
                ip = np.sum(zr_cur[s] * np.conj(zr_cur[0]))
                rel_phases.append(float(np.angle(ip)) if abs(ip) > 1e-24 else 0.0)

        _, _, pth = evaluate_wavepacket_localization(e_cur, rel_phases)
        peak_thetas.append(pth)
        zr_prev, za_prev = zr_cur, za_cur

    ops_end = extract_covariant_operators(U, O8)
    fr_end = build_frame_from_sym8(O8, ops_end["G_out"])

    # 最終ステップでの合成波束局在度
    rel_phases_end = [0.0]
    for s in range(1, 4):
        ip = np.sum(zr_prev[s] * np.conj(zr_prev[0]))
        rel_phases_end.append(float(np.angle(ip)) if abs(ip) > 1e-24 else 0.0)
    fwhm_end, p2m_end, pth_end = evaluate_wavepacket_localization(e_last, rel_phases_end)

    # 各スロットの生存比 E_end / E_init
    surv_ratios = [
        (e_last[s] / e_init[s]) if e_init[s] > 1e-18 else 0.0 for s in range(4)
    ]
    clock_ratios = [
        (cum_dth[s] / cum_dth[0]) if (cum_dth[0] > 1e-9 and e_last[s] > 1e-15) else float("nan")
        for s in range(4)
    ]

    # 系の健全性判定
    intact_nrm = abs(nrm_hist[-1] - 0.430963) < 0.02
    intact_3d = (fr_end["rank"] == 3 and fr_end["x2_over_im"] > 0.90 and fr_end["e3_v3_align"] > 0.95)
    n_surv_harm = sum(1 for s in range(1, 4) if e_last[s] > 1e-6)

    if not (intact_nrm and intact_3d):
        verdict = "BROKEN_PHASE_COLLAPSE"
    elif n_surv_harm == 0:
        verdict = "SURVIVED_BG_BUT_HARMONICS_DIED"
    else:
        verdict = f"PASS_COEXIST({n_surv_harm}_harmonics,FWHM={fwhm_end:.3f})"

    return {
        "label": label,
        "verdict": verdict,
        "nrm_start": float(nrm_hist[0]),
        "nrm_end": float(nrm_hist[-1]),
        "x2_im_start": fr0["x2_over_im"],
        "x2_im_end": fr_end["x2_over_im"],
        "quat_end": fr_end["e3_v3_align"],
        "leak_max": leak_max,
        "E_init": e_init,
        "E_end": e_last,
        "surv_ratios": surv_ratios,
        "clock_ratios": clock_ratios,
        "fwhm_end": fwhm_end,
        "peak_to_mean_end": p2m_end,
        "peak_theta_end": pth_end,
        "n_surv_harmonics": n_surv_harm,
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
    log(f"Case 2 解凍状態（S2, S3）空き直交 j チャネル（b=2..7）への 2〜4 次倍音注入テスト v0 ({N_STEPS} ステップ)")
    log(f"入力: {NPZ_PATH} | 反復: 無改変フル 64^3 tri_prod_fast | 乱数ゼロ")
    log("=" * 126)

    cases = []
    for base_name, key in [("S2", "U_tau1000"), ("S3", "U_tau5000")]:
        U_base = data[key]

        # 1. 対照群（注入なし）
        cases.append((f"{base_name}_ctrl_no_inj", U_base.copy()))

        # 2. Pattern A: 同骨格・位相シフト倍音（振幅スイープ ε = 0.05, 0.20, 0.50, 1.00）
        for eps in (0.05, 0.20, 0.50, 1.00):
            specs = [
                (2, eps, 0.25, "same_outer"),
                (3, eps, 0.50, "same_outer"),
                (4, eps, 0.75, "same_outer"),
            ]
            cases.append((f"{base_name}_PatA_uniform_eps{eps:.2f}", build_injected_state(U_base, specs)))

        # 3. Pattern C: 側波帯抑制（ハン窓的重み 0.75, 0.50, 0.25 × scale=0.50）
        specs_win = [
            (2, 0.375, 0.25, "same_outer"),
            (3, 0.250, 0.50, "same_outer"),
            (4, 0.125, 0.75, "same_outer"),
        ]
        cases.append((f"{base_name}_PatC_windowed", build_injected_state(U_base, specs_win)))

        # 4. Pattern B1: 外側空間倍音変調 (outer_axis_weight, ε=0.20)
        specs_b1 = [
            (2, 0.20, 0.25, "outer_axis_weight"),
            (3, 0.20, 0.50, "outer_axis_weight"),
            (4, 0.20, 0.75, "outer_axis_weight"),
        ]
        cases.append((f"{base_name}_PatB1_outer_mod_eps0.20", build_injected_state(U_base, specs_b1)))

        # 5. Pattern B2: 外側 i<->k 転置混合 (outer_conj_ik, ε=0.20)
        specs_b2 = [
            (2, 0.20, 0.25, "outer_conj_ik"),
            (3, 0.20, 0.50, "outer_conj_ik"),
            (4, 0.20, 0.75, "outer_conj_ik"),
        ]
        cases.append((f"{base_name}_PatB2_outer_conj_eps0.20", build_injected_state(U_base, specs_b2)))

    results = []
    csv_rows = []

    log(
        "  ケース名                     | 判定                               | ||P||end | x²/im  | e3·v3² | "
        "E_end [S1, S2, S3, S4]            | 時計比 [2/1, 3/1, 4/1] | FWHM  | P/avg"
    )
    log("-" * 126)

    for label, U0 in cases:
        r = run_case(label, U0, O8, n_steps=N_STEPS)
        results.append(r)
        e_str = ",".join(f"{x:.4f}" for x in r["E_end"])
        c_str = ",".join(f"{x:.3f}" if np.isfinite(x) else "  nan" for x in r["clock_ratios"][1:])
        log(
            f"  {label:28s} | {r['verdict']:34s} | {r['nrm_end']:.6f} | {r['x2_im_end']:.4f} | {r['quat_end']:.4f} | "
            f"[{e_str}] | [{c_str}] | {r['fwhm_end']:.3f} | {r['peak_to_mean_end']:5.2f}"
        )
        csv_rows.append({
            "label": label,
            "verdict": r["verdict"],
            "nrm_start": r["nrm_start"],
            "nrm_end": r["nrm_end"],
            "x2_im_end": r["x2_im_end"],
            "quat_end": r["quat_end"],
            "leak_max": r["leak_max"],
            "E1_init": r["E_init"][0], "E2_init": r["E_init"][1], "E3_init": r["E_init"][2], "E4_init": r["E_init"][3],
            "E1_end": r["E_end"][0], "E2_end": r["E_end"][1], "E3_end": r["E_end"][2], "E4_end": r["E_end"][3],
            "clk2_1": r["clock_ratios"][1], "clk3_1": r["clock_ratios"][2], "clk4_1": r["clock_ratios"][3],
            "fwhm_end": r["fwhm_end"],
            "peak_to_mean_end": r["peak_to_mean_end"],
            "n_surv_harmonics": r["n_surv_harmonics"],
        })

    elapsed = time.time() - t0
    log(f"\n完了 (所要時間: {elapsed:.2f}s)")

    with open(OUT_TXT, "w", encoding="utf-8") as f:
        f.write("\n".join(lines) + "\n")

    with open(OUT_JSON, "w", encoding="utf-8") as f:
        json.dump({"input_npz": NPZ_PATH, "n_steps": N_STEPS, "results": results}, f, ensure_ascii=False, indent=2)

    if csv_rows:
        with open(OUT_CSV, "w", encoding="utf-8", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(csv_rows[0].keys()))
            w.writeheader()
            w.writerows(csv_rows)

    print(f"\n出力保存先:\n  {OUT_TXT}\n  {OUT_JSON}\n  {OUT_CSV}")


if __name__ == "__main__":
    main()
