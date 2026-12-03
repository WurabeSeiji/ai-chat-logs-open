#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
倍音注入済み Case 2 解凍状態に対する D1''〜D4'' 再検証スクリプト v0：
直交 j チャネル（b=2..7）への 2〜4 次倍音注入で無傷共存・1/4 局在を達成した代表 4 状態と
対照 2 状態（計 6 状態）に対し、無改変フル 64×64×64 tri_prod_fast で
D1''（G_2 不変 3 軸）・D2''（時計脱同期と W 保存）・D3''（MDS グラム実効次元）・
D4''（統合 xyzt 軌道・波束ピーク位置移動と群速度）を一括再検証する。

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
from tri_loop_D1_relational_axes_readout_v0 import build_g2_rotation, rotate_outer_64d
from tri_loop_D1_case2_thawed_relational_axes_v0 import (
    extract_covariant_operators,
    build_frame_from_sym8,
    subspace_distance,
)
from tri_loop_D2_case2_thawed_clocks_and_W_v0 import complex_step_angle
from tri_loop_D3_hp2_gravity_and_multishell_gram_v0 import extract_state_vertex_W
from tri_loop_D3_case2_thawed_mds_gram_v0 import (
    extract_all_active_vertex_W,
    build_log_geodesic_D,
    analyze_distance_matrix,
)
from tri_loop_case2_harmonic_channel_injection_v0 import (
    build_injected_state,
    extract_slot_complex,
    evaluate_wavepacket_localization,
)


NPZ_PATH = "results/tri_loop_n64_tau10000_case2_exact_states.npz"
OUT_TXT = "results/tri_loop_D1_to_D4_harmonic_injected_v0.txt"
OUT_JSON = "results/tri_loop_D1_to_D4_harmonic_injected_v0.json"
OUT_CSV = "results/D1_to_D4_harmonic_injected_summary_v0.csv"

N_STEPS = 1000
CHECKPOINTS = (100, 250, 500, 750, 1000)


def wrap(x):
    return float((x + np.pi) % (2.0 * np.pi) - np.pi)


def step_tri(U):
    P = tri_prod_fast(U)
    nrm = float(np.linalg.norm(P))
    if nrm < 1e-15:
        return np.zeros_like(U), 0.0
    return P / nrm, nrm


def run_d1_to_d4(label, U0, O8, R8_g2, n_steps=N_STEPS):
    # =========================================================================
    # [D1''] G_2 回転不変性チェック (step 0 & step 5)
    # =========================================================================
    U_a = U0.copy()
    U_b = rotate_outer_64d(U0, R8_g2)
    g2_diffs = []
    for st in (0, 5):
        if st == 5:
            for _ in range(5):
                U_a, _ = step_tri(U_a)
                U_b, _ = step_tri(U_b)
        oa = extract_covariant_operators(U_a, O8)
        ob = extract_covariant_operators(U_b, O8)
        fa = build_frame_from_sym8(O8, oa["G_out"])
        fb = build_frame_from_sym8(O8, ob["G_out"])
        ev_diff = float(np.max(np.abs(np.linalg.eigvalsh(oa["G_out"]) - np.linalg.eigvalsh(ob["G_out"]))))
        x2_diff = abs(fa["x2_over_im"] - fb["x2_over_im"])
        g2_diffs.append(max(ev_diff, x2_diff))
    g2_max_diff = max(g2_diffs)

    # =========================================================================
    # 本追跡 (0..N_STEPS): D1'', D2'', D3'', D4'' を同時計測
    # =========================================================================
    U = U0.copy()
    ops0 = extract_covariant_operators(U, O8)
    fr0 = build_frame_from_sym8(O8, ops0["G_out"])
    P0 = fr0["P_xyz"]

    e_init, zr_prev, za_prev, _ = extract_slot_complex(U)

    cum_dth = [0.0, 0.0, 0.0, 0.0]
    win_dth_first = [0.0, 0.0, 0.0, 0.0]   # steps 1..50
    win_dth_second = [0.0, 0.0, 0.0, 0.0]  # steps 51..100

    x2_im_hist = [fr0["x2_over_im"]]
    e3_v3_hist = [fr0["e3_v3_align"]]
    W2_hist = [fr0["W2_frac"]]
    drift_hist = [0.0]
    nrm_hist = []
    checkpoint_logs = []

    peak_theta_hist = []
    fwhm_hist = []
    p2m_hist = []

    # 初期ピーク位置
    rel0 = [0.0] + [
        float(np.angle(np.sum(zr_prev[s] * np.conj(zr_prev[0]))))
        if abs(np.sum(zr_prev[s] * np.conj(zr_prev[0]))) > 1e-24 else 0.0
        for s in range(1, 4)
    ]
    fw0, pm0, pt0 = evaluate_wavepacket_localization(e_init, rel0)
    fwhm_hist.append(fw0)
    p2m_hist.append(pm0)
    peak_theta_hist.append(pt0)

    e_last = e_init
    for t in range(1, n_steps + 1):
        U, nrm = step_tri(U)
        nrm_hist.append(nrm)
        e_cur, zr_cur, za_cur, _ = extract_slot_complex(U)
        e_last = e_cur

        rel_p = [0.0]
        for s in range(4):
            ang, _ = complex_step_angle(zr_cur[s], zr_prev[s])
            if np.isfinite(ang):
                da = abs(ang)
                cum_dth[s] += da
                if t <= n_steps // 2:
                    win_dth_first[s] += da
                else:
                    win_dth_second[s] += da
            if s > 0:
                ip = np.sum(zr_cur[s] * np.conj(zr_cur[0]))
                rel_p.append(float(np.angle(ip)) if abs(ip) > 1e-24 else 0.0)

        fw, pm, pt = evaluate_wavepacket_localization(e_cur, rel_p)
        fwhm_hist.append(fw)
        p2m_hist.append(pm)
        peak_theta_hist.append(pt)

        if t in CHECKPOINTS:
            ops = extract_covariant_operators(U, O8)
            fr = build_frame_from_sym8(O8, ops["G_out"])
            x2_im_hist.append(fr["x2_over_im"])
            e3_v3_hist.append(fr["e3_v3_align"])
            W2_hist.append(fr["W2_frac"])
            drift_hist.append(subspace_distance(P0, fr["P_xyz"]))
            pt_now = float(np.unwrap(peak_theta_hist)[-1] - peak_theta_hist[0])
            checkpoint_logs.append({
                "step": t,
                "nrm": float(nrm),
                "x2_im": float(fr["x2_over_im"]),
                "e3_v3": float(fr["e3_v3_align"]),
                "E": list(e_cur),
                "fwhm": float(fw),
                "peak_disp": pt_now,
            })

        zr_prev, za_prev = zr_cur, za_cur

    # D3'': 最終状態 (step=100) での対数最短路 MDS グラム (View 1: IK, View 3: ALL)
    _, W_ik = extract_state_vertex_W(U)
    D_geo_ik, _, miss_ik, _ = build_log_geodesic_D(W_ik)
    st_ik = analyze_distance_matrix(D_geo_ik, "ik")

    _, W_all = extract_all_active_vertex_W(U)
    D_geo_all, _, miss_all, _ = build_log_geodesic_D(W_all)
    st_all = analyze_distance_matrix(D_geo_all, "all")

    # D4'': 波束ピーク位置 θ_peak(t) のアンラップ移動量と群速度 v_g = Δθ_peak / ΔΘ_1
    pt_unw = np.unwrap(peak_theta_hist)
    total_peak_disp = float(pt_unw[-1] - pt_unw[0])
    step_peak_diffs = np.diff(pt_unw)
    vg_mean = float(total_peak_disp / max(cum_dth[0], 1e-12))
    # 移動の直線性（一定群速度か揺らぎか）：|総変位| / Σ|1歩変位| (1.0=完全定速直進, 0=その場往復)
    path_len = float(np.sum(np.abs(step_peak_diffs)))
    straightness = (abs(total_peak_disp) / path_len) if path_len > 1e-9 else 0.0

    # 時計比
    clk_tot = [
        (cum_dth[s] / cum_dth[0]) if (cum_dth[0] > 1e-9 and e_last[s] > 1e-15) else float("nan")
        for s in range(4)
    ]
    clk_w1 = [
        (win_dth_first[s] / win_dth_first[0]) if (win_dth_first[0] > 1e-9 and e_last[s] > 1e-15) else float("nan")
        for s in range(4)
    ]
    clk_w2 = [
        (win_dth_second[s] / win_dth_second[0]) if (win_dth_second[0] > 1e-9 and e_last[s] > 1e-15) else float("nan")
        for s in range(4)
    ]

    return {
        "label": label,
        "nrm_start": float(nrm_hist[0]),
        "nrm_end": float(nrm_hist[-1]),
        # D1''
        "d1_g2_max_diff": g2_max_diff,
        "d1_x2_im_end": float(x2_im_hist[-1]),
        "d1_e3_v3_end": float(e3_v3_hist[-1]),
        "d1_max_drift": float(np.nanmax(drift_hist)),
        # D2''
        "d2_E_end": e_last,
        "d2_t1_cum": float(cum_dth[0]),
        "d2_clk_tot": clk_tot[1:],
        "d2_clk_w1": clk_w1[1:],
        "d2_clk_w2": clk_w2[1:],
        "d2_W2_mean": float(np.mean(W2_hist)),
        "d2_W2_std": float(np.std(W2_hist)),
        # D3''
        "d3_ik_n": st_ik["n"],
        "d3_ik_miss": miss_ik,
        "d3_ik_sig": [st_ik["n_pos"], st_ik["n_neg"], st_ik["n_zero"]],
        "d3_ik_deff": st_ik["d_eff_pr"],
        "d3_ik_top3": st_ik["top3_ratio"],
        "d3_all_n": st_all["n"],
        "d3_all_miss": miss_all,
        "d3_all_sig": [st_all["n_pos"], st_all["n_neg"], st_all["n_zero"]],
        "d3_all_deff": st_all["d_eff_pr"],
        "d3_all_top3": st_all["top3_ratio"],
        "d3_all_neg": st_all["neg_eigs"][:3],
        # D4''
        "d4_fwhm_start": float(fwhm_hist[0]),
        "d4_fwhm_end": float(fwhm_hist[-1]),
        "d4_p2m_end": float(p2m_hist[-1]),
        "d4_peak_disp_rad": total_peak_disp,
        "d4_peak_path_rad": path_len,
        "d4_straightness": straightness,
        "d4_vg_per_t1": vg_mean,
        "checkpoints": checkpoint_logs,
    }


def main():
    t0 = time.time()
    os.makedirs("results", exist_ok=True)

    if not os.path.exists(NPZ_PATH):
        raise FileNotFoundError(f"入力ファイルが見つかりません: {NPZ_PATH}")

    data = np.load(NPZ_PATH)
    O8 = np.array(make_mult_table(8), dtype=np.float64)
    R8_g2, err_g2 = build_g2_rotation(O8)

    U_s2 = data["U_tau1000"]
    U_s3 = data["U_tau5000"]

    cases = [
        ("S2_ctrl", U_s2.copy()),
        ("S2_PatA_eps1.00", build_injected_state(U_s2, [(2, 1.0, 0.25, "same_outer"), (3, 1.0, 0.50, "same_outer"), (4, 1.0, 0.75, "same_outer")])),
        ("S2_PatC_windowed", build_injected_state(U_s2, [(2, 0.375, 0.25, "same_outer"), (3, 0.250, 0.50, "same_outer"), (4, 0.125, 0.75, "same_outer")])),
        ("S2_PatB1_outer_mod", build_injected_state(U_s2, [(2, 0.20, 0.25, "outer_axis_weight"), (3, 0.20, 0.50, "outer_axis_weight"), (4, 0.20, 0.75, "outer_axis_weight")])),
        ("S3_ctrl", U_s3.copy()),
        ("S3_PatC_windowed", build_injected_state(U_s3, [(2, 0.375, 0.25, "same_outer"), (3, 0.250, 0.50, "same_outer"), (4, 0.125, 0.75, "same_outer")])),
    ]

    lines = []

    def log(s=""):
        print(s, flush=True)
        lines.append(s)

    log("=" * 126)
    log(f"倍音注入済み Case 2 解凍状態（6 ケース）に対する D1''〜D4'' 統合再検証レポート ({N_STEPS} ステップ)")
    log(f"入力: {NPZ_PATH} | 反復: 無改変フル 64^3 tri_prod_fast | G_2 O_8 誤差: {err_g2:.3e} | 乱数ゼロ")
    log("=" * 126)

    results = []
    csv_rows = []

    for label, U0 in cases:
        r = run_d1_to_d4(label, U0, O8, R8_g2, n_steps=N_STEPS)
        results.append(r)

        def flist(arr, p=4):
            return "[" + ",".join(f"{x:.{p}f}" if np.isfinite(x) else "nan" for x in arr) + "]"

        log(f"\n### {label} | ||P||: {r['nrm_start']:.5f} -> {r['nrm_end']:.5f}")
        log(
            f"  [D1'' 3軸 & G2]  G2_max_diff={r['d1_g2_max_diff']:.2e} | "
            f"x²/im={r['d1_x2_im_end']:.5f}, e3·v3²={r['d1_e3_v3_end']:.5f}, max_drift={r['d1_max_drift']:.5f}"
        )
        log(
            f"  [D2'' 時計 & W]  E_end={flist(r['d2_E_end'],4)} | Θ1={r['d2_t1_cum']:.2f} | "
            f"時計比 tot={flist(r['d2_clk_tot'],4)} (前半={flist(r['d2_clk_w1'],4)}, 後半={flist(r['d2_clk_w2'],4)}) | "
            f"W²={r['d2_W2_mean']:.5f}±{r['d2_W2_std']:.2e}"
        )
        log(
            f"  [D3'' MDSグラム] IK(N={r['d3_ik_n']:2d}, miss={100*r['d3_ik_miss']:4.1f}%): sig={r['d3_ik_sig']}, "
            f"d_eff={r['d3_ik_deff']:.3f}, top3={r['d3_ik_top3']:.4f} | "
            f"ALL(N={r['d3_all_n']:2d}, miss={100*r['d3_all_miss']:4.1f}%): sig={r['d3_all_sig']}, "
            f"d_eff={r['d3_all_deff']:.3f}, top3={r['d3_all_top3']:.4f}, neg={flist(r['d3_all_neg'],2)}"
        )
        log(
            f"  [D4'' 波束軌道]  FWHM: {r['d4_fwhm_start']:.3f} -> {r['d4_fwhm_end']:.3f} (P/avg={r['d4_p2m_end']:.2f}) | "
            f"ピーク変位 Δθ={r['d4_peak_disp_rad']:+.4f} rad (総経路={r['d4_peak_path_rad']:.4f}, 直線性={r['d4_straightness']:.4f}) | "
            f"群速度 v_g=Δθ/Θ1={r['d4_vg_per_t1']:+.5f}"
        )
        for cp in r["checkpoints"]:
            log(
                f"    @step {cp['step']:4d}: ||P||={cp['nrm']:.5f}, x²/im={cp['x2_im']:.4f}, e3·v3²={cp['e3_v3']:.4f}, "
                f"E={flist(cp['E'],4)}, FWHM={cp['fwhm']:.3f}, Δθ={cp['peak_disp']:+.4f}"
            )

        csv_rows.append({
            "label": label,
            "nrm_end": r["nrm_end"],
            "d1_g2_diff": r["d1_g2_max_diff"],
            "d1_x2_im": r["d1_x2_im_end"],
            "d1_e3_v3": r["d1_e3_v3_end"],
            "d1_drift": r["d1_max_drift"],
            "d2_t1": r["d2_t1_cum"],
            "d2_clk2": r["d2_clk_tot"][0],
            "d2_clk3": r["d2_clk_tot"][1],
            "d2_clk4": r["d2_clk_tot"][2],
            "d2_W2_mean": r["d2_W2_mean"],
            "d2_W2_std": r["d2_W2_std"],
            "d3_ik_deff": r["d3_ik_deff"],
            "d3_all_n": r["d3_all_n"],
            "d3_all_deff": r["d3_all_deff"],
            "d3_all_top3": r["d3_all_top3"],
            "d4_fwhm_end": r["d4_fwhm_end"],
            "d4_p2m_end": r["d4_p2m_end"],
            "d4_peak_disp": r["d4_peak_disp_rad"],
            "d4_straightness": r["d4_straightness"],
            "d4_vg": r["d4_vg_per_t1"],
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
