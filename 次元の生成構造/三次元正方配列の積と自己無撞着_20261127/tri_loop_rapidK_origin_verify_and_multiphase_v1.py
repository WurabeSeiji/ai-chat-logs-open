#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
段階 1（論文の原点確保の対照実験）＆ 段階 2（同一条件・同一判定による多相転移比較）
統一測定ランナー v1。

v0 からの改訂点（v0 は改変せず保持）：
1. 10,000 歩長期追跡 (long10000 / inj10000) に、4 スロットごとのエネルギー配分 (slot_E)、
   絶対値累積位相 (slot_cum_dth)・直近絶対値 (slot_step_dth) に加えて、
   符号付き累積位相 (slot_cum_signed_dth)・直近符号付き進み (slot_step_signed_dth)・
   符号付き時計比 (slot_signed_clock_ratios)・相対位相 (slot_rel_phase)・射影距離 (d1_proj) を追加。
   さらに全 10,001 歩の時系列 (nrm, step_diff_L2, d1_proj, slot_E, slot_signed_dth) を
   .npz へ 1 ケースごとに逐次保存（後から任意の区間・窓を再解析可能）。
   チェックポイントに t=10, 20, 60 を追加し、実験 A (60 歩) との直接接続を可能化。
2. 全出力 JSON に _provenance (script_name, script_sha256, imported_scripts_sha256,
   input_npz, input_npz_sha256) を自動刻印。
3. inj10000 に --patterns オプションを追加（既定は速報 K 同一の 4 パターン、PatB2 も追加指定可）。
4. 段階 1 の 6 スイート (d1, d2, d3, d4, inj60, inj1000) の計算・判定本体は v0 および速報 K と 100% 同一。
"""
import argparse
import hashlib
import json
import math
import os
import pathlib
import sys
import time
import numpy as np

from bm_product_algebra_tables_v0 import make_mult_table
from tri_loop_large_crystal_v0 import tri_prod_fast, proj_dist
from tri_loop_D1_relational_axes_readout_v0 import build_g2_rotation, rotate_outer_64d
import tri_loop_D1_case2_thawed_relational_axes_v0 as d1_mod
import tri_loop_D3_case2_thawed_mds_gram_v0 as d3_mod
from tri_loop_D1_case2_thawed_relational_axes_v0 import (
    extract_covariant_operators,
    build_frame_from_sym8,
    subspace_distance,
    subspace_overlap,
)
from tri_loop_D2_case2_thawed_clocks_and_W_v0 import (
    analyze_candidate as run_d2_candidate,
    complex_step_angle,
)
from tri_loop_D3_hp2_gravity_and_multishell_gram_v0 import extract_state_vertex_W
from tri_loop_D3_case2_thawed_mds_gram_v0 import (
    extract_all_active_vertex_W,
    build_log_geodesic_D,
    analyze_distance_matrix,
)
from tri_loop_D4_case2_integrated_xyzt_readout_v0 import run_candidate as run_d4_candidate
from tri_loop_case2_harmonic_channel_injection_v0 import (
    build_injected_state,
    extract_slot_complex,
    run_case as run_inj60_case,
)
from tri_loop_D1_to_D4_harmonic_injected_v0 import run_d1_to_d4

TOL = 1e-15
RAPIDK_SNAPSHOTS = d1_mod.SNAPSHOTS

REF_JSONS = {
    "d1": "results/tri_loop_D1_case2_thawed_relational_axes_v0.json",
    "d2": "results/tri_loop_D2_case2_thawed_clocks_and_W_v0.json",
    "d3": "results/tri_loop_D3_case2_thawed_mds_gram_v0.json",
    "d4": "results/tri_loop_D4_case2_integrated_xyzt_readout_v0.json",
    "inj60": "results/tri_loop_case2_harmonic_channel_injection_v0.json",
    "inj1000": "results/tri_loop_D1_to_D4_harmonic_injected_v0.json",
}

INJ_PATTERN_TABLE = {
    "ctrl": None,
    "PatA_eps1.00": [(2, 1.0, 0.25, "same_outer"), (3, 1.0, 0.50, "same_outer"), (4, 1.0, 0.75, "same_outer")],
    "PatC_windowed": [(2, 0.375, 0.25, "same_outer"), (3, 0.250, 0.50, "same_outer"), (4, 0.125, 0.75, "same_outer")],
    "PatB1_outer_mod": [(2, 0.20, 0.25, "outer_axis_weight"), (3, 0.20, 0.50, "outer_axis_weight"), (4, 0.20, 0.75, "outer_axis_weight")],
    "PatB2_outer_conj": [(2, 0.20, 0.25, "outer_conj_ik"), (3, 0.20, 0.50, "outer_conj_ik"), (4, 0.20, 0.75, "outer_conj_ik")],
}


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def make_provenance(npz_path):
    this_file = pathlib.Path(__file__).resolve()
    base_dir = this_file.parent
    dep_names = [
        "tri_loop_large_crystal_v0.py",
        "tri_loop_D1_case2_thawed_relational_axes_v0.py",
        "tri_loop_D2_case2_thawed_clocks_and_W_v0.py",
        "tri_loop_D3_case2_thawed_mds_gram_v0.py",
        "tri_loop_D4_case2_integrated_xyzt_readout_v0.py",
        "tri_loop_case2_harmonic_channel_injection_v0.py",
        "tri_loop_D1_to_D4_harmonic_injected_v0.py",
    ]
    return {
        "script_name": this_file.name,
        "script_sha256": sha256_file(this_file),
        "imported_scripts_sha256": {
            fn: sha256_file(base_dir / fn) for fn in dep_names if (base_dir / fn).exists()
        },
        "input_npz": str(npz_path),
        "input_npz_sha256": sha256_file(npz_path),
    }


def step_tri(U):
    P = tri_prod_fast(U)
    nrm = float(np.linalg.norm(P))
    if nrm < 1e-15:
        return np.zeros_like(U), 0.0
    return P / nrm, nrm


def compare_recursive(new_obj, ref_obj, path="", tol=TOL):
    """参照 JSON オブジェクトの全数値・全文字列を再帰照合し (ok, max_diff, first_err) を返す。"""
    if isinstance(ref_obj, dict):
        if not isinstance(new_obj, dict):
            return False, float("inf"), f"{path}: type mismatch ({type(new_obj)} vs dict)"
        max_d = 0.0
        for k, rv in ref_obj.items():
            if k in ("input_npz", "elapsed_sec", "_provenance"):
                continue
            if k not in new_obj:
                return False, float("inf"), f"{path}.{k}: missing key"
            ok, d, err = compare_recursive(new_obj[k], rv, f"{path}.{k}", tol)
            if not ok:
                return False, d, err
            max_d = max(max_d, d)
        return True, max_d, ""

    if isinstance(ref_obj, list):
        if not isinstance(new_obj, list) or len(new_obj) != len(ref_obj):
            return False, float("inf"), f"{path}: list len mismatch"
        max_d = 0.0
        for i, (nv, rv) in enumerate(zip(new_obj, ref_obj)):
            ok, d, err = compare_recursive(nv, rv, f"{path}[{i}]", tol)
            if not ok:
                return False, d, err
            max_d = max(max_d, d)
        return True, max_d, ""

    if isinstance(ref_obj, bool) or isinstance(ref_obj, str) or ref_obj is None:
        if new_obj != ref_obj:
            return False, float("inf"), f"{path}: value mismatch ({new_obj!r} vs {ref_obj!r})"
        return True, 0.0, ""

    if isinstance(ref_obj, (int, float)):
        if not isinstance(new_obj, (int, float)):
            return False, float("inf"), f"{path}: numeric type mismatch"
        nf, rf = float(new_obj), float(ref_obj)
        if math.isnan(rf) and math.isnan(nf):
            return True, 0.0, ""
        if math.isinf(rf) and math.isinf(nf) and (rf > 0) == (nf > 0):
            return True, 0.0, ""
        d = abs(nf - rf)
        if d > tol:
            return False, d, f"{path}: numeric diff {d:.3e} > {tol:.1e} ({nf} vs {rf})"
        return True, d, ""

    return True, 0.0, ""


def eval_d1(data, snaps, O8, R8_g2, err_g2, npz_path):
    scalar_keys = [
        "t2_frac", "x2_frac", "W2_frac", "x2_over_im", "x2_over_Rp2",
        "top3_eig_over_im", "quat_closure_ratio", "e3_v3_align", "log_x2_frac", "log_norm",
    ]
    out = {
        "input_npz": npz_path,
        "g2_o8_err": err_g2,
        "test1_g2_invariance": {},
        "test2_trajectories": {},
        "test3_verdicts": {},
    }
    check_steps = set(d1_mod.CHECK_STEPS)
    max_steps = d1_mod.MAX_STEPS

    for snap_id, tau0, key, phase in snaps:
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
            ev_rot_diff = float(np.max(np.abs(np.linalg.eigvalsh(op1["H_rot"]) - np.linalg.eigvalsh(op2["H_rot"]))))
            ev_ani_diff = float(np.max(np.abs(np.linalg.eigvalsh(op1["H_aniso"]) - np.linalg.eigvalsh(op2["H_aniso"]))))
            diffs = [abs(f1[k] - f2[k]) for k in scalar_keys if np.isfinite(f1[k]) and np.isfinite(f2[k])]
            g2_rec[f"step_{step}"] = {
                "rank": [f1["rank"], f2["rank"]],
                "max_scalar_diff": max(diffs) if diffs else 0.0,
                "H_rot_eig_diff": ev_rot_diff,
                "H_aniso_eig_diff": ev_ani_diff,
            }
        out["test1_g2_invariance"][snap_id] = g2_rec

    for snap_id, tau0, key, phase in snaps:
        U = data[key].copy()
        P0 = None
        traj = []
        for step in range(max_steps + 1):
            if step in check_steps:
                ops = extract_covariant_operators(U, O8)
                fg = build_frame_from_sym8(O8, ops["G_out"])
                fr = build_frame_from_sym8(O8, ops["H_rot"])
                fa = build_frame_from_sym8(O8, ops["H_aniso"])
                if step == 0:
                    P0 = fg["P_xyz"]
                drift0 = subspace_distance(P0, fg["P_xyz"]) if (P0 is not None and fg["P_xyz"] is not None) else float("nan")
                ov_ra = subspace_overlap(fr["P_xyz"], fa["P_xyz"]) if (fr["rank"] == 3 and fa["rank"] == 3) else float("nan")
                traj.append({
                    "snap_id": snap_id, "tau0": tau0, "phase": phase, "step": step,
                    "g_rank": fg["rank"], "t2_frac": fg["t2_frac"], "x2_frac": fg["x2_frac"],
                    "W2_frac": fg["W2_frac"], "x2_over_im": fg["x2_over_im"],
                    "top3_eig_over_im": fg["top3_eig_over_im"], "quat_closure_ratio": fg["quat_closure_ratio"],
                    "e3_v3_align": fg["e3_v3_align"], "x2_over_Rp2": fg["x2_over_Rp2"],
                    "log_x2_frac": fg["log_x2_frac"], "frame_drift_from_0": drift0,
                    "E_rot_in": ops["E_rot_in"], "E_aniso_in": ops["E_aniso_in"],
                    "rot_rank": fr["rank"], "rot_x2_over_im": fr["x2_over_im"],
                    "aniso_rank": fa["rank"], "aniso_x2_over_im": fa["x2_over_im"],
                    "overlap_rot_aniso": ov_ra, "deg_gap_12": fg["deg_gap_12"], "deg_gap_23": fg["deg_gap_23"],
                })
            if step < max_steps:
                U, _ = step_tri(U)
        out["test2_trajectories"][snap_id] = traj

        g2_ok = (
            out["test1_g2_invariance"][snap_id]["step_0"]["max_scalar_diff"] < 1e-11
            and out["test1_g2_invariance"][snap_id]["step_5"]["max_scalar_diff"] < 1e-11
        )
        ranks = [r["g_rank"] for r in traj]
        x2_ims = [r["x2_over_im"] for r in traj]
        q_clos = [r["quat_closure_ratio"] for r in traj]
        drifts = [r["frame_drift_from_0"] for r in traj if np.isfinite(r["frame_drift_from_0"])]

        all_rank3 = all(rk == 3 for rk in ranks)
        nontrivial_3d = all(x > 0.55 for x in x2_ims)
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

        out["test3_verdicts"][snap_id] = {
            "verdict": verdict,
            "g2_ok": g2_ok,
            "all_rank3": all_rank3,
            "x2_over_im_range": [min_x2_im, max_x2_im],
            "mean_quat_closure": mean_q,
            "max_frame_drift_0_to_40": max_drift,
        }
    return out


def eval_d2(data, snaps, O8, npz_path):
    res = [run_d2_candidate(data[key], snap_id, tau0, phase, O8, n_steps=60) for snap_id, tau0, key, phase in snaps]
    return {"input_npz": npz_path, "n_steps": 60, "results": res}


def eval_d3(data, snaps, npz_path):
    check_steps = set(d3_mod.CHECK_STEPS)
    max_steps = d3_mod.MAX_STEPS
    out = {"input_npz": npz_path, "snapshots": {}, "verdicts": {}}
    for snap_id, tau0, key, phase in snaps:
        U = data[key].copy()
        snap_traj = []
        for step in range(max_steps + 1):
            if step in check_steps:
                _, W_ik = extract_state_vertex_W(U)
                D_geo_ik, D_raw_ik, miss_ik, _ = build_log_geodesic_D(W_ik)
                st_geo_ik = analyze_distance_matrix(D_geo_ik, "ik_geo")
                st_raw_ik = analyze_distance_matrix(D_raw_ik, "ik_raw")

                _, W_all = extract_all_active_vertex_W(U)
                D_geo_all, _, miss_all, _ = build_log_geodesic_D(W_all)
                st_geo_all = analyze_distance_matrix(D_geo_all, "all_geo")

                snap_traj.append({
                    "snap_id": snap_id, "tau0": tau0, "phase": phase, "step": step,
                    "ik_n": st_geo_ik["n"], "ik_missing_frac": miss_ik,
                    "ik_geo_pos": st_geo_ik["n_pos"], "ik_geo_neg": st_geo_ik["n_neg"], "ik_geo_zero": st_geo_ik["n_zero"],
                    "ik_geo_d_eff": st_geo_ik["d_eff_pr"], "ik_geo_top1": st_geo_ik["top1_ratio"],
                    "ik_geo_top2": st_geo_ik["top2_ratio"], "ik_geo_top3": st_geo_ik["top3_ratio"],
                    "ik_geo_top5_pos": st_geo_ik["top5_pos"], "ik_geo_neg_eigs": st_geo_ik["neg_eigs"],
                    "ik_raw_pos": st_raw_ik["n_pos"], "ik_raw_neg": st_raw_ik["n_neg"], "ik_raw_d_eff": st_raw_ik["d_eff_pr"],
                    "all_n": st_geo_all["n"], "all_missing_frac": miss_all,
                    "all_geo_pos": st_geo_all["n_pos"], "all_geo_neg": st_geo_all["n_neg"], "all_geo_zero": st_geo_all["n_zero"],
                    "all_geo_d_eff": st_geo_all["d_eff_pr"], "all_geo_top1": st_geo_all["top1_ratio"],
                    "all_geo_top2": st_geo_all["top2_ratio"], "all_geo_top3": st_geo_all["top3_ratio"],
                    "all_geo_top5_pos": st_geo_all["top5_pos"], "all_geo_neg_eigs": st_geo_all["neg_eigs"],
                })
            if step < max_steps:
                U, _ = step_tri(U)
        out["snapshots"][snap_id] = snap_traj
        last = snap_traj[-1]

        def classify_view(n_pos, n_neg, d_eff, top2, top3):
            if n_pos == 0:
                return "DEGENERATE_ZERO"
            if d_eff > 6.0 and top3 < 0.50:
                return "FAIL_HIGH_DIM_SIMPLEX"
            if top2 > 0.95 or d_eff < 2.1:
                return "COLLAPSED_1D_OR_2D"
            if n_neg == 1 and 2.1 <= d_eff <= 4.5 and top3 >= 0.85:
                return "PASS_3D_PLUS_1_LORENTZ"
            if 2.1 <= d_eff <= 4.5 and top3 >= 0.80:
                return f"PARTIAL_3D_LIKE(neg={n_neg})"
            return f"NON_3D(pos={n_pos},neg={n_neg},pr={d_eff:.2f})"

        out["verdicts"][snap_id] = {
            "view1_ik": classify_view(last["ik_geo_pos"], last["ik_geo_neg"], last["ik_geo_d_eff"], last["ik_geo_top2"], last["ik_geo_top3"]),
            "view3_all": classify_view(last["all_geo_pos"], last["all_geo_neg"], last["all_geo_d_eff"], last["all_geo_top2"], last["all_geo_top3"]),
            "step40_ik_top5": last["ik_geo_top5_pos"],
            "step40_ik_neg": last["ik_geo_neg_eigs"],
            "step40_all_top5": last["all_geo_top5_pos"],
            "step40_all_neg": last["all_geo_neg_eigs"],
        }
    return out


def eval_d4(data, snaps, O8, npz_path):
    res = [run_d4_candidate(data[key], snap_id, tau0, phase, O8, n_steps=100) for snap_id, tau0, key, phase in snaps]
    return {"input_npz": npz_path, "n_steps": 100, "results": res}


def build_inj60_cases(data, base_list):
    cases = []
    for base_name, key in base_list:
        U_base = data[key]
        cases.append((f"{base_name}_ctrl_no_inj", U_base.copy()))
        for eps in (0.05, 0.20, 0.50, 1.00):
            specs = [(2, eps, 0.25, "same_outer"), (3, eps, 0.50, "same_outer"), (4, eps, 0.75, "same_outer")]
            cases.append((f"{base_name}_PatA_uniform_eps{eps:.2f}", build_injected_state(U_base, specs)))
        specs_win = [(2, 0.375, 0.25, "same_outer"), (3, 0.250, 0.50, "same_outer"), (4, 0.125, 0.75, "same_outer")]
        cases.append((f"{base_name}_PatC_windowed", build_injected_state(U_base, specs_win)))
        specs_b1 = [(2, 0.20, 0.25, "outer_axis_weight"), (3, 0.20, 0.50, "outer_axis_weight"), (4, 0.20, 0.75, "outer_axis_weight")]
        cases.append((f"{base_name}_PatB1_outer_mod_eps0.20", build_injected_state(U_base, specs_b1)))
        specs_b2 = [(2, 0.20, 0.25, "outer_conj_ik"), (3, 0.20, 0.50, "outer_conj_ik"), (4, 0.20, 0.75, "outer_conj_ik")]
        cases.append((f"{base_name}_PatB2_outer_conj_eps0.20", build_injected_state(U_base, specs_b2)))
    return cases


def eval_inj60(data, base_list, O8, npz_path):
    cases = build_inj60_cases(data, base_list)
    results = [run_inj60_case(label, U0, O8, n_steps=60) for label, U0 in cases]
    return {"input_npz": npz_path, "n_steps": 60, "results": results}


def eval_inj1000(data, base_specs, O8, R8_g2, npz_path):
    results = []
    for label, key, specs in base_specs:
        U_base = data[key]
        U0 = U_base.copy() if specs is None else build_injected_state(U_base, specs)
        results.append(run_d1_to_d4(label, U0, O8, R8_g2, n_steps=1000))
    return {"input_npz": npz_path, "n_steps": 1000, "results": results}


def _run_long10000_single(label, U0, O8):
    """10,000 歩長期追跡（12 CP + 急変自動記録 + 4 スロット絶対値/符号付き位相 + 全 10,001 歩時系列保存）。"""
    cps = {0, 10, 20, 60, 100, 250, 500, 1000, 2000, 5000, 7500, 10000}
    n_tot = 10001
    U = U0.copy()
    traj = []
    prev_nrm = None
    jump_count = 0
    last_jump_step = -999

    ts_nrm = np.full(n_tot, np.nan, dtype=np.float64)
    ts_step_diff = np.full(n_tot, np.nan, dtype=np.float64)
    ts_d1_proj = np.full(n_tot, np.nan, dtype=np.float64)
    ts_slot_E = np.full((n_tot, 4), np.nan, dtype=np.float64)
    ts_slot_signed_dth = np.full((n_tot, 4), np.nan, dtype=np.float64)

    e_cur, zr_prev, _, _ = extract_slot_complex(U)
    cum_dth = [0.0, 0.0, 0.0, 0.0]
    cum_signed_dth = [0.0, 0.0, 0.0, 0.0]
    step_dth = [0.0, 0.0, 0.0, 0.0]
    step_signed_dth = [0.0, 0.0, 0.0, 0.0]

    for t in range(0, n_tot):
        if t == 0:
            P0 = tri_prod_fast(U)
            nrm = float(np.linalg.norm(P0))
            step_diff = float("nan")
            d1_val = 0.0
            zr_cur = zr_prev
            step_dth = [0.0, 0.0, 0.0, 0.0]
            step_signed_dth = [0.0, 0.0, 0.0, 0.0]
        else:
            U_next, nrm = step_tri(U)
            step_diff = float(np.linalg.norm(U_next - U))
            d1_val = float(proj_dist(U, U_next))
            U = U_next
            e_cur, zr_cur, _, _ = extract_slot_complex(U)
            step_dth = []
            step_signed_dth = []
            for s in range(4):
                ang, _ = complex_step_angle(zr_cur[s], zr_prev[s])
                if np.isfinite(ang):
                    sa = float(ang)
                    da = abs(sa)
                    cum_dth[s] += da
                    cum_signed_dth[s] += sa
                    step_dth.append(da)
                    step_signed_dth.append(sa)
                else:
                    step_dth.append(float("nan"))
                    step_signed_dth.append(float("nan"))
            zr_prev = zr_cur

        ts_nrm[t] = nrm
        ts_step_diff[t] = step_diff
        ts_d1_proj[t] = d1_val
        ts_slot_E[t, :] = e_cur
        ts_slot_signed_dth[t, :] = step_signed_dth

        is_cp = (t in cps)
        is_jump = (prev_nrm is not None and abs(nrm - prev_nrm) > 2e-3)
        record_jump = is_jump and (jump_count < 60 or t - last_jump_step >= 10)

        if is_cp or record_jump:
            if is_jump:
                jump_count += 1
                last_jump_step = t
            U6 = U.reshape(8, 8, 8, 8, 8, 8).transpose(0, 2, 4, 1, 3, 5).reshape(512, 512)
            sv = np.linalg.svd(U6, compute_uv=False)

            rel_phase = [0.0]
            for s in range(1, 4):
                ip = np.sum(zr_cur[s] * np.conj(zr_cur[0]))
                rel_phase.append(float(np.angle(ip)) if abs(ip) > 1e-24 else float("nan"))
            clk_ratios = [
                (cum_dth[s] / cum_dth[0]) if (cum_dth[0] > 1e-12 and e_cur[s] > 1e-15) else float("nan")
                for s in range(1, 4)
            ]
            signed_clk_ratios = [
                (cum_signed_dth[s] / cum_signed_dth[0]) if (abs(cum_signed_dth[0]) > 1e-12 and e_cur[s] > 1e-15) else float("nan")
                for s in range(1, 4)
            ]

            frame_err = ""
            try:
                ops = extract_covariant_operators(U, O8)
                fr = build_frame_from_sym8(O8, ops["G_out"])
                x2_im = float(fr["x2_over_im"])
                e3_v3 = float(fr["e3_v3_align"])
                w2_fr = float(fr["W2_frac"])
            except Exception as exc:
                x2_im = float("nan")
                e3_v3 = float("nan")
                w2_fr = float("nan")
                frame_err = repr(exc)

            rec_pt = {
                "step": t,
                "is_jump": bool(is_jump),
                "nrm": nrm,
                "step_diff_L2": step_diff,
                "d1_proj": d1_val,
                "sv_top4": [float(x) for x in sv[:4]],
                "x2_over_im": x2_im,
                "e3_v3_align": e3_v3,
                "W2_frac": w2_fr,
                "slot_E": [float(x) for x in e_cur],
                "slot_cum_dth": [float(x) for x in cum_dth],
                "slot_cum_signed_dth": [float(x) for x in cum_signed_dth],
                "slot_step_dth": [float(x) for x in step_dth],
                "slot_step_signed_dth": [float(x) for x in step_signed_dth],
                "slot_rel_phase": rel_phase,
                "slot_clock_ratios": clk_ratios,
                "slot_signed_clock_ratios": signed_clk_ratios,
            }
            if frame_err:
                rec_pt["frame_err"] = frame_err
            traj.append(rec_pt)
        prev_nrm = nrm

    ts_pack = {
        f"{label}__ts_nrm": ts_nrm,
        f"{label}__ts_step_diff_L2": ts_step_diff,
        f"{label}__ts_d1_proj": ts_d1_proj,
        f"{label}__ts_slot_E": ts_slot_E,
        f"{label}__ts_slot_signed_dth": ts_slot_signed_dth,
    }
    return {"label": label, "jump_count": jump_count, "trajectory": traj}, U.copy(), ts_pack


def eval_long10000(data, keys, O8, npz_path, out_json, out_npz, prov):
    results = []
    final_states = {}
    out_obj = {"_provenance": prov, "input_npz": npz_path, "n_steps": 10000, "results": results}
    for idx, k in enumerate(keys, 1):
        ts = time.time()
        rec, U_end, ts_pack = _run_long10000_single(k, data[k], O8)
        results.append(rec)
        final_states[f"{k}__t10000"] = U_end
        final_states.update(ts_pack)
        with open(out_json, "w", encoding="utf-8") as f:
            json.dump(out_obj, f, ensure_ascii=False, indent=2)
        np.savez_compressed(out_npz, **final_states)
        print(f"  [long10000 {idx}/{len(keys)}] {k} saved ({time.time() - ts:.1f}s)", flush=True)
    return out_obj, final_states


def eval_inj10000(data, keys, O8, npz_path, out_json, out_npz, prov, pattern_names):
    results = []
    final_states = {}
    out_obj = {"_provenance": prov, "input_npz": npz_path, "n_steps": 10000, "patterns": pattern_names, "results": results}
    total = len(keys) * len(pattern_names)
    idx = 0
    for k in keys:
        U_base = data[k]
        for pname in pattern_names:
            specs = INJ_PATTERN_TABLE[pname]
            idx += 1
            ts = time.time()
            label = f"{k}_{pname}"
            U0 = U_base.copy() if specs is None else build_injected_state(U_base, specs)
            rec, U_end, ts_pack = _run_long10000_single(label, U0, O8)
            results.append(rec)
            final_states[f"{label}__t0"] = U0.copy()
            final_states[f"{label}__t10000"] = U_end
            final_states.update(ts_pack)
            with open(out_json, "w", encoding="utf-8") as f:
                json.dump(out_obj, f, ensure_ascii=False, indent=2)
            np.savez_compressed(out_npz, **final_states)
            print(f"  [inj10000 {idx}/{total}] {label} saved ({time.time() - ts:.1f}s)", flush=True)
    return out_obj, final_states


def run_origin_verify(npz_path, skip_1000=False, verify_tag="v1"):
    t0 = time.time()
    if not os.path.exists(npz_path):
        raise FileNotFoundError(f"新対照台帳が見つかりません: {npz_path}")
    prov = make_provenance(npz_path)
    data = np.load(npz_path)
    O8 = np.array(make_mult_table(8), dtype=np.float64)
    R8_g2, err_g2 = build_g2_rotation(O8)

    suites = ["d1", "d2", "d3", "d4", "inj60"] + ([] if skip_1000 else ["inj1000"])
    out_txt = os.path.join("results", f"rapidK_origin_verify_{verify_tag}.txt")
    if os.path.exists(out_txt):
        raise FileExistsError(f"段階 1 ログが既に存在するため上書きを中止しました: {out_txt}")
    for s in suites:
        vj = os.path.join("results", f"rapidK_origin_verify_{s}_{verify_tag}.json")
        if os.path.exists(vj):
            raise FileExistsError(f"段階 1 JSON が既に存在するため上書きを中止しました: {vj}")

    lines = [
        "=" * 96,
        f"段階 1：速報 K 同一条件・同一判定による原点対照実験 (origin-verify, tag={verify_tag})",
        f"測定器: {prov['script_name']} (sha256={prov['script_sha256'][:16]}...)",
        f"入力新台帳: {npz_path} (sha256={prov['input_npz_sha256'][:16]}...) | 許容誤差: <= {TOL:.1e}",
        "=" * 96,
    ]
    all_ok = True

    for s in suites:
        ref_path = REF_JSONS[s]
        if not os.path.exists(ref_path):
            msg = f"[FAIL] {s:8s} | 参照 JSON 欠落: {ref_path}"
            print(msg, flush=True)
            lines.append(msg)
            all_ok = False
            continue
        ref_obj = json.load(open(ref_path, "r", encoding="utf-8"))
        ts = time.time()
        if s == "d1":
            new_obj = eval_d1(data, RAPIDK_SNAPSHOTS, O8, R8_g2, err_g2, npz_path)
        elif s == "d2":
            new_obj = eval_d2(data, RAPIDK_SNAPSHOTS, O8, npz_path)
        elif s == "d3":
            new_obj = eval_d3(data, RAPIDK_SNAPSHOTS, npz_path)
        elif s == "d4":
            new_obj = eval_d4(data, RAPIDK_SNAPSHOTS, O8, npz_path)
        elif s == "inj60":
            new_obj = eval_inj60(data, [("S2", "U_tau1000"), ("S3", "U_tau5000")], O8, npz_path)
        elif s == "inj1000":
            base_specs = [
                ("S2_ctrl", "U_tau1000", None),
                ("S2_PatA_eps1.00", "U_tau1000", INJ_PATTERN_TABLE["PatA_eps1.00"]),
                ("S2_PatC_windowed", "U_tau1000", INJ_PATTERN_TABLE["PatC_windowed"]),
                ("S2_PatB1_outer_mod", "U_tau1000", INJ_PATTERN_TABLE["PatB1_outer_mod"]),
                ("S3_ctrl", "U_tau5000", None),
                ("S3_PatC_windowed", "U_tau5000", INJ_PATTERN_TABLE["PatC_windowed"]),
            ]
            new_obj = eval_inj1000(data, base_specs, O8, R8_g2, npz_path)

        new_obj["_provenance"] = prov
        verify_json = os.path.join("results", f"rapidK_origin_verify_{s}_{verify_tag}.json")
        with open(verify_json, "w", encoding="utf-8") as vf:
            json.dump(new_obj, vf, ensure_ascii=False, indent=2)

        ok, max_d, err = compare_recursive(new_obj, ref_obj, path=s, tol=TOL)
        dt = time.time() - ts
        if ok:
            msg = f"[PASS] {s:8s} | max_diff={max_d:.3e} (<= {TOL:.1e}) | ref={ref_path} | {dt:.1f}s"
        else:
            msg = f"[FAIL] {s:8s} | {err} | ref={ref_path} | {dt:.1f}s"
            all_ok = False
        print(msg, flush=True)
        lines.append(msg)

    lines.append("-" * 96)
    lines.append(f"総合判定: {'[PASS] 速報 K と完全一致（v1 原点確保完了）' if all_ok else '[FAIL] 不一致あり'} | 総所要時間: {time.time() - t0:.1f}s")
    with open(out_txt, "w", encoding="utf-8") as f:
        f.write("\n".join(lines) + "\n")
    print(f"ログ保存: {out_txt}", flush=True)
    if not all_ok:
        sys.exit(1)


def run_multiphase(suite, npz_path, keys, out_prefix, pattern_names):
    if not os.path.exists(npz_path):
        raise FileNotFoundError(f"入力 .npz が見つかりません: {npz_path}")
    prov = make_provenance(npz_path)
    data = np.load(npz_path)
    O8 = np.array(make_mult_table(8), dtype=np.float64)
    R8_g2, err_g2 = build_g2_rotation(O8)

    snaps = []
    for k in keys:
        tau_str = k.replace("U_tau", "").replace("U_pre", "")
        tau0 = int(tau_str) if tau_str.isdigit() else -1
        snaps.append((k, tau0, k, f"from:{os.path.basename(npz_path)}"))

    out_json = os.path.join("results", f"{out_prefix}_{suite}_v1.json")
    if os.path.exists(out_json):
        raise FileExistsError(f"出力ファイルが既に存在するため上書きを中止しました: {out_json}")
    out_npz = os.path.join("results", f"{out_prefix}_{suite}_final_states_v1.npz")
    if suite in ("long10000", "inj10000") and os.path.exists(out_npz):
        raise FileExistsError(f"最終状態 .npz が既に存在するため上書きを中止しました: {out_npz}")

    t0 = time.time()
    final_states = None
    if suite == "d1":
        res = eval_d1(data, snaps, O8, R8_g2, err_g2, npz_path)
    elif suite == "d2":
        res = eval_d2(data, snaps, O8, npz_path)
    elif suite == "d3":
        res = eval_d3(data, snaps, npz_path)
    elif suite == "d4":
        res = eval_d4(data, snaps, O8, npz_path)
    elif suite == "inj60":
        res = eval_inj60(data, [(k, k) for k in keys], O8, npz_path)
    elif suite == "inj1000":
        base_specs = []
        for k in keys:
            for pname in pattern_names:
                base_specs.append((f"{k}_{pname}", k, INJ_PATTERN_TABLE[pname]))
        res = eval_inj1000(data, base_specs, O8, R8_g2, npz_path)
    elif suite == "long10000":
        res, final_states = eval_long10000(data, keys, O8, npz_path, out_json, out_npz, prov)
    elif suite == "inj10000":
        res, final_states = eval_inj10000(data, keys, O8, npz_path, out_json, out_npz, prov, pattern_names)
    else:
        raise ValueError(f"Unknown suite: {suite}")

    res["_provenance"] = prov
    with open(out_json, "w", encoding="utf-8") as f:
        json.dump(res, f, ensure_ascii=False, indent=2)
    if final_states is not None:
        np.savez_compressed(out_npz, **final_states)
        print(f"[DONE] suite={suite}, keys={len(keys)}, saved={out_json} & {out_npz} ({time.time() - t0:.1f}s)", flush=True)
    else:
        print(f"[DONE] suite={suite}, keys={len(keys)}, saved={out_json} ({time.time() - t0:.1f}s)", flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--mode", choices=["origin-verify", "run"], required=True)
    p.add_argument("--npz", default="results/tri_loop_n64_tau10000_case2_control_states.npz")
    p.add_argument("--skip-1000", action="store_true")
    p.add_argument("--verify-tag", default="v1")
    p.add_argument("--suite", choices=["d1", "d2", "d3", "d4", "inj60", "inj1000", "long10000", "inj10000"])
    p.add_argument("--keys", help="カンマ区切りのキー名")
    p.add_argument("--patterns", default="ctrl,PatA_eps1.00,PatC_windowed,PatB1_outer_mod", help="inj1000/inj10000 用パターン名")
    p.add_argument("--out-prefix", default="multiphase")
    args = p.parse_args()

    if args.mode == "origin-verify":
        run_origin_verify(args.npz, skip_1000=args.skip_1000, verify_tag=args.verify_tag)
    else:
        if not args.suite or not args.keys:
            p.error("--mode run では --suite と --keys が必須です")
        pnames = [x.strip() for x in args.patterns.split(",") if x.strip()]
        for pn in pnames:
            if pn not in INJ_PATTERN_TABLE:
                p.error(f"Unknown pattern: {pn} (allowed: {list(INJ_PATTERN_TABLE.keys())})")
        run_multiphase(args.suite, args.npz, [x.strip() for x in args.keys.split(",") if x.strip()], args.out_prefix, pnames)
