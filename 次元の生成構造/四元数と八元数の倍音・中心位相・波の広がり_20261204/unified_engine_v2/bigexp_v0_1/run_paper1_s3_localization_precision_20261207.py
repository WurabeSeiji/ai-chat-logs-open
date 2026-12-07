#!/usr/bin/env python3
"""
Paper 1 Standalone Precision Measurement Script (2026-12-07, rev 3).
Title scope: Single-Body S3 (H4) Localization, Waveform Preservation, Strong-Coupling Phase Transition,
             3-Axis Lattice Anisotropy, and Turnaround/Phase-Lock Dynamics on N=64 (O8 x O8).

=============================================================================
DEFINITIONS (reproducible, zero randomness, unmodified tri_bigexp_mp_engine)
=============================================================================
1. Orthogonal decomposition of unit-norm N=64 state T (||T||_F = 1):
   Reshape T into T6[A,B,C,a,b,c] with i=8A+a, j=8B+b, k=8C+c.
   - Background channel B: b in {0, 1}; Particle (probe) channel P: b in probe_b (dynamically {4,5}).
   - Uniform background projection B0 = |O8_hat><O8_hat| B_mat, distortion dB = B_mat - B0_mat.
   - t = ||B0||_F, R = ||dB||_F, Q = ||P||_F  (t^2 + R^2 + Q^2 = 1).

2. S3 4-component coordinate candidates:
   - Probe H4 4-slice projection (on unit-norm state T):
       q_B(tau) = <H4|_B (x) M_probe_ref, P(tau)> in C  for B in {0, 1, 2, 3}
     where H4|_B is the unit-norm slice of H4{0,1,2,3} with middle index B.
   - Background 4-component diagonal profile:
       b_B(tau) = sqrt(sum_{a,b,c} |B6[0, B, B, a, b, c]|^2) for B in {0, 1, 2, 3}.
   - Pre-normalization raw scale is recorded alongside every step:
       q_norm(tau) = sqrt(sum_B |q_B(tau)|^2), plus raw trajectory.tsv k_tri, norm_log2, eff_tri_norm.

3. Great-circle vs small-circle test (uncentered SVD + angular span):
   Stack real/imag components of q_B(tau) (without subtracting the mean) into matrix X(tau x d)
   and compute SVD singular values s_k. The fraction (s_0^2 + s_1^2) / sum(s_k^2) measures how
   closely the trajectory lies on a 2D plane passing through the origin (great circle on S3).
   To distinguish true great-circle motion from near-stationary trajectories, the maximum angular
   span max_tau arccos(<x_hat(tau), x_hat(10)>) is also recorded.

4. Winding / unwrapping Nyquist check:
   From 1-step snapshots (tau = 0..400), compute per-step phase jump |Delta theta(tau)| in [0, 180 deg],
   unwrapped phase series, net winding, and unambiguous-unwrapping flag (max_jump < 180 deg).

5. High-precision 45-degree lock test (mpmath, 256 & 512-bit two-precision):
   Compute |pr_imag_frac - 0.5| and |bg_imag_frac - 0.5| in 512-bit mpmath (>30 digits) on both
   512-bit and 256-bit states (at tau=1000, 4000), together with theta_q0_deg and rel_q1_q0_deg.

6. Series 1C initial state formula:
   P0(eps_re, eps_im, phi0) = eps_re * H4{0,1,2,3} + eps_im * exp(i * phi0) * H4|_{B=1}
   (added on probe_b channel to unit-norm stable background H from state_tau_000400.tri2).

7. Disk management for 1-step runs:
   By default (--keep-1step-states is False), after extracting all 401 per-step observables into
   summary.json, intermediate .tri2 files other than milestones {0,10,40,100,200,280,340,400}
   are pruned so the run directory stays compact (~25 MB instead of ~1.1 GB) while remaining
   100% reproducible by re-running this script.

8. (rev 3) Center-phase readout fields added to Series 1C (initial states, engine, precisions, steps unchanged):
   On the stored rev 2 states of amp_base_2to1_p90 (tau = 0, 10, 40, 100, 200, 280), the inner 2x2 block over
   (a, c) in active_ac of the sampled background and probe components has the form alpha*I + beta*J
   (J = [[0, 1], [-1, 0]]), and this inner angle differs from step to step in the background as well.
   The rev 2 projection q_B uses one fixed inner reference, so its length and sign follow that angle.
   rev 3 records, for every step, the projection onto the J-rotated reference as well (qJ), and the same
   pair of projections for the background (uniform: bg_u, bg_uJ; outer edges (0, m, m): bg_d, bg_dJ),
   so that the probe can be read relative to the background of the same step.
   All rev 2 output fields are kept as they are; the new fields are stored unrounded in
   traj_1step_aux, aux_check_p256 and long4000[*].aux / aux_p256. Outputs go to paper1_s3_precision_v2.

9. (rev 4) Per-outer-block readout added to Series 1C (initial states, engine, precisions, steps unchanged):
   The slice projections q_B, qJ fold each slice into one complex number, so where the added state sits
   inside and outside the slices is not recorded. rev 4 records, for every step of the 512-bit 1-step run
   and for every outer block (A, B, C) (8 x 8 x 8), the energy of the probe channel (b in probe_b) and of the
   background channel (b in {0, 1}), and the projections of both onto the inner pattern M8 and onto its
   J-rotated partner. It is recorded only for the conditions listed in BLOCK_READOUT_TAGS and saved as
   series_1C_asym_matrix/<tag>_block_readout_1step_p512.npz (array "data"; rev 5: all 13 conditions, compressed
   because most blocks are zero; rev 4 wrote one uncompressed .npy for amp_base_2to1_p90 only).
   All rev 2 / rev 3 output fields are kept as they are.
=============================================================================

Inputs:
  - runs/n64_control_bigexp_500/I1_prec512/states/state_tau_000400.tri2
  - tri_bigexp_mp_engine (unmodified binary)

Outputs:
  - runs/paper1_s3_precision_v2/summary.json
  - runs/paper1_s3_precision_v2/report.txt
"""

from __future__ import annotations
import argparse
import json
import math
import os
import subprocess
import sys
import time
import mpmath
import numpy as np

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
REF_DIR = os.path.normpath(os.path.join(SCRIPT_DIR, "..", "..", "..", "三次元正方配列の積と自己無撞着_20261127"))

sys.path.insert(0, SCRIPT_DIR)
sys.path.insert(0, REF_DIR)

import tri_bigexp_io as tbio
from bm_product_algebra_tables_v0 import make_mult_table
from run_and_analyze_n64_stage2_3_probes import extract_H_and_M8, write_superposed_init, build_hurwitz_probe, ENGINE, H_SRC
from run_and_analyze_h4_asym_imag import build_outer_subset_probe
from run_and_analyze_h4b_plus_even import write_real_init, build_imag_args
from run_and_analyze_localized_asym_imag import load_complex_or_real_array
from analyze_n64_curvature_rt_20261206 import decompose_state
from analyze_xyzt_and_3axis_readings_20261206 import measure_3axis_bg_profile

OUT_BASE = os.path.join(SCRIPT_DIR, "runs", "paper1_s3_precision_v2")  # rev 3: v1 outputs are kept untouched
O8 = make_mult_table(8)
KEEP_MILESTONES_1STEP = {0, 10, 40, 100, 200, 280, 340, 400}
# rev 3: per-step fields added for the center-phase readout (stored unrounded)
AUX_KEYS = ("pr_tot", "q_re", "q_im", "qJ", "bg_u", "bg_uJ", "bg_d", "bg_dJ")
# rev 4: per-outer-block readout, recorded only for the conditions listed here
BLOCK_READOUT_TAGS = ("amp_weak_2to1_p90", "amp_base_2to1_p90", "amp_strong_2to1_p90", "ratio_4to1_p90",
                      "ratio_1to1_p90", "strong_phase_ref", "phi_0deg", "phi_30deg", "phi_45deg", "phi_60deg",
                      "phi_120deg", "phi_180deg", "phi_m90deg")  # rev 5: all Series 1C conditions
BLOCK_FIELDS = ("pr_e", "bg_e", "z_pr_re", "z_pr_im", "zJ_pr_re", "zJ_pr_im", "z_bg_re", "z_bg_im", "zJ_bg_re", "zJ_bg_im")


def inner_rot90(flat: np.ndarray, active_ac: list[int]) -> np.ndarray:
    """rev 3: apply J = [[0, 1], [-1, 0]] to the inner index a (a in active_ac) of a flat (64,64,64) reference."""
    p, q = active_ac
    a6 = flat.reshape(8, 8, 8, 8, 8, 8)  # axes (A, a, B, b, C, c) since i = 8A + a, j = 8B + b, k = 8C + c
    out = np.zeros_like(a6)
    out[:, p] = a6[:, q]
    out[:, q] = -a6[:, p]
    return out.ravel()


def build_aux_refs(m8_unit: dict, active_ac: list[int], slice_refs: dict[int, np.ndarray]) -> dict:
    """rev 3: unit-norm references for the center-phase readout.
    slice_J[m] : inner_rot90 of the existing probe slice reference slice_refs[m]
    bg_u, bg_uJ: uniform background O8 (x) M8 (b in {0, 1}) and its inner_rot90
    bg_d[m], bg_dJ[m]: background outer edge (0, m, m) (x) M8 (b in {0, 1}) and its inner_rot90
    """
    def bg_ref(triples: list[tuple[int, int, int, int]]) -> np.ndarray:
        arr = np.zeros((64, 64, 64), dtype=np.complex128)
        for A, B, C, sgn in triples:
            for a in active_ac:
                for b in (0, 1):
                    for c in active_ac:
                        arr[A * 8 + a, B * 8 + b, C * 8 + c] = sgn * float(m8_unit[(a, b, c)])
        arr /= np.linalg.norm(arr)
        return arr.ravel()

    all_edges = [(A, B, C, O8[A][B][C]) for A in range(8) for B in range(8) for C in range(8) if O8[A][B][C] != 0]
    bg_u = bg_ref(all_edges)
    bg_d = {m: bg_ref([(0, m, m, O8[0][m][m])]) for m in range(4)}
    return {
        "slice_J": {m: inner_rot90(slice_refs[m], active_ac) for m in range(4)},
        "bg_u": bg_u,
        "bg_uJ": inner_rot90(bg_u, active_ac),
        "bg_d": bg_d,
        "bg_dJ": {m: inner_rot90(bg_d[m], active_ac) for m in range(4)},
    }


def build_block_refs(m8_unit: dict, active_ac: list[int]) -> dict:
    """rev 4: inner pattern W[a, b_index, c] = M8 (as given, no rescaling) and WJ = J applied to the index a
    (the same J = [[0, 1], [-1, 0]] as inner_rot90)."""
    W = np.zeros((8, 2, 8), dtype=np.float64)
    for a in active_ac:
        for bi in (0, 1):
            for c in active_ac:
                W[a, bi, c] = float(m8_unit[(a, bi, c)])
    p, q = active_ac
    WJ = np.zeros_like(W)
    WJ[p] = W[q]
    WJ[q] = -W[p]
    return {"W": W, "WJ": WJ}


def extract_block_readout(path: str, probe_b: list[int], block_refs: dict) -> np.ndarray:
    """rev 4: readout per outer block (A, B, C) of the same unit-norm state as extract_step_observables (same loader).
    pr_e, bg_e : sum of |component|^2 over the inner indices, probe channel (b in probe_b) / background channel (b in {0, 1})
    z_pr, zJ_pr: sum over inner indices of W * component and WJ * component, probe channel
    z_bg, zJ_bg: the same for the background channel
    Returns a float64 array of shape (8, 8, 8, len(BLOCK_FIELDS)); no division, no sign factor is applied."""
    T, _, _ = load_complex_or_real_array(path)
    T6 = T.reshape(8, 8, 8, 8, 8, 8).transpose(0, 2, 4, 1, 3, 5)
    B6 = T6[:, :, :, :, [0, 1], :]
    P6 = T6[:, :, :, :, probe_b, :]
    out = np.zeros((8, 8, 8, len(BLOCK_FIELDS)), dtype=np.float64)
    out[..., 0] = np.sum(P6.real ** 2 + P6.imag ** 2, axis=(3, 4, 5))
    out[..., 1] = np.sum(B6.real ** 2 + B6.imag ** 2, axis=(3, 4, 5))
    col = 2
    for X6 in (P6, B6):
        for ref in (block_refs["W"], block_refs["WJ"]):
            z = np.einsum("abc,ABCabc->ABC", ref, X6)
            out[..., col] = z.real
            out[..., col + 1] = z.imag
            col += 2
    return out


def run_engine(args: list[str]) -> str:
    p = subprocess.run([ENGINE] + args, capture_output=True, text=True)
    if p.returncode != 0:
        raise RuntimeError(f"Engine failed ({p.returncode}): {p.stderr}")
    return p.stdout.strip()


def highprec_imag_frac_mpmath(path: str, probe_b: list[int], prec_bits: int = 512) -> dict:
    """Compute |pr_imag_frac - 0.5| and |bg_imag_frac - 0.5| in 512-bit mpmath (>30 digits)."""
    with mpmath.workprec(prec_bits):
        is_complex = False
        entries = []
        with open(path, "r", encoding="utf-8") as f:
            for line in f:
                if line.startswith("FORMAT"):
                    is_complex = "COMPLEX" in line
                    break
            if not is_complex:
                return {
                    "is_complex": False,
                    "pr_imag_frac_str": "0",
                    "pr_diff_0p5_str": "-0.5",
                    "pr_abs_diff_0p5_log10": None,
                    "bg_imag_frac_str": "0",
                    "bg_diff_0p5_str": "-0.5",
                    "bg_abs_diff_0p5_log10": None,
                }
            for line in f:
                parts = line.split()
                if len(parts) != 7:
                    continue
                i, j, k = int(parts[0]), int(parts[1]), int(parts[2])
                rm_s, re = parts[3], int(parts[4])
                im_s, ie = parts[5], int(parts[6])
                if rm_s == "0" and im_s == "0":
                    continue
                em = max(re if rm_s != "0" else -10**30, ie if im_s != "0" else -10**30)
                entries.append((i, j, k, rm_s, re, im_s, ie, em))
        if not entries:
            return {"is_complex": True}
        emax = max(x[7] for x in entries)
        bg_re2 = mpmath.mpf(0)
        bg_im2 = mpmath.mpf(0)
        pr_re2 = mpmath.mpf(0)
        pr_im2 = mpmath.mpf(0)
        pb_set = set(probe_b)
        for i, j, k, rm_s, re, im_s, ie, _ in entries:
            b = j % 8
            rv = mpmath.ldexp(tbio.hex_mant_to_mpf(rm_s), re - emax) if (rm_s != "0" and re - emax >= -prec_bits - 64) else mpmath.mpf(0)
            iv = mpmath.ldexp(tbio.hex_mant_to_mpf(im_s), ie - emax) if (im_s != "0" and ie - emax >= -prec_bits - 64) else mpmath.mpf(0)
            if b in (0, 1):
                bg_re2 += rv * rv
                bg_im2 += iv * iv
            elif b in pb_set:
                pr_re2 += rv * rv
                pr_im2 += iv * iv
        pr_tot = pr_re2 + pr_im2
        bg_tot = bg_re2 + bg_im2
        pr_f = pr_im2 / pr_tot if pr_tot > 0 else mpmath.mpf(0)
        bg_f = bg_im2 / bg_tot if bg_tot > 0 else mpmath.mpf(0)
        half = mpmath.mpf("0.5")
        return {
            "is_complex": True,
            "pr_imag_frac_str": mpmath.nstr(pr_f, 35),
            "pr_diff_0p5_str": mpmath.nstr(pr_f - half, 20),
            "pr_abs_diff_0p5_log10": float(mpmath.log10(abs(pr_f - half))) if pr_f != half else -999.0,
            "bg_imag_frac_str": mpmath.nstr(bg_f, 35),
            "bg_diff_0p5_str": mpmath.nstr(bg_f - half, 20),
            "bg_abs_diff_0p5_log10": float(mpmath.log10(abs(bg_f - half))) if bg_f != half else -999.0,
        }


def extract_step_observables(path: str, probe_b: list[int], slice_refs: dict[int, np.ndarray], aux_refs: dict | None = None) -> dict:
    """Fast per-step observables for 1-step trajectory analysis (Series 1C)."""
    T, nz, dom = load_complex_or_real_array(path)
    T6 = T.reshape(8, 8, 8, 8, 8, 8).transpose(0, 2, 4, 1, 3, 5)
    B6 = T6[:, :, :, :, [0, 1], :]
    P6 = T6[:, :, :, :, probe_b, :]

    edge_bg = np.sum(B6.real ** 2 + B6.imag ** 2, axis=(3, 4, 5))
    bg_011_over_022 = float(edge_bg[0, 1, 1] / edge_bg[0, 2, 2]) if edge_bg[0, 2, 2] > 0 else 0.0
    bg_044_over_022 = float(edge_bg[0, 4, 4] / edge_bg[0, 2, 2]) if edge_bg[0, 2, 2] > 0 else 0.0
    b4 = [float(math.sqrt(edge_bg[0, B, B])) for B in range(4)]

    pr_abs2 = P6.real ** 2 + P6.imag ** 2
    pr_tot = float(np.sum(pr_abs2))
    pr_03s = float(np.sum(pr_abs2[:4])) / pr_tot if pr_tot > 0 else 0.0
    pr_im_frac = float(np.sum(P6.imag ** 2)) / pr_tot if pr_tot > 0 else 0.0
    bg_abs2 = B6.real ** 2 + B6.imag ** 2
    bg_im_frac = float(np.sum(B6.imag ** 2)) / max(float(np.sum(bg_abs2)), 1e-30)

    P_flat = T.ravel()
    q_re, q_im = [], []
    for B_idx in range(4):
        z = complex(np.vdot(slice_refs[B_idx], P_flat))
        q_re.append(float(z.real))
        q_im.append(float(z.imag))
    q_norm = math.sqrt(sum(r * r + im * im for r, im in zip(q_re, q_im)))

    theta_q0_deg = math.degrees(math.atan2(q_im[0], q_re[0])) if (q_re[0] != 0 or q_im[0] != 0) else 0.0
    z_rel_10 = complex(q_re[1], q_im[1]) * np.conj(complex(q_re[0], q_im[0]))
    rel_10_deg = math.degrees(math.atan2(z_rel_10.imag, z_rel_10.real)) if abs(z_rel_10) > 1e-30 else 0.0

    out = {
        "nz": nz,
        "dom_nz": dom,
        "bg_011_over_022": bg_011_over_022,
        "bg_044_over_022": bg_044_over_022,
        "b4_diag": b4,
        "pr_tot": pr_tot,
        "pr_03s": pr_03s,
        "pr_im_frac": pr_im_frac,
        "bg_im_frac": bg_im_frac,
        "q_re": q_re,
        "q_im": q_im,
        "q_norm": q_norm,
        "theta_q0_deg": theta_q0_deg,
        "rel_q1_q0_deg": rel_10_deg,
    }
    if aux_refs is not None:
        # rev 3: projections [re, im] onto the added references (same unit-norm state T, same np.vdot as q_B)
        def proj(ref: np.ndarray) -> list[float]:
            z = complex(np.vdot(ref, P_flat))
            return [float(z.real), float(z.imag)]

        out["qJ"] = [proj(aux_refs["slice_J"][m]) for m in range(4)]
        out["bg_u"] = proj(aux_refs["bg_u"])
        out["bg_uJ"] = proj(aux_refs["bg_uJ"])
        out["bg_d"] = [proj(aux_refs["bg_d"][m]) for m in range(4)]
        out["bg_dJ"] = [proj(aux_refs["bg_dJ"][m]) for m in range(4)]
    return out


def analyze_uncentered_svd_and_winding(traj_rows: list[dict]) -> dict:
    """Compute uncentered SVD great-circle ratio, angular span, and unwrapped winding / Nyquist check."""
    # Evaluate steady segment tau >= 10 for great-circle & span (avoids tau=0..5 dress transient)
    steady = traj_rows[10:]
    X8 = np.array([r["q_re"] + r["q_im"] for r in steady], dtype=np.float64)
    X4_abs = np.array([[math.hypot(r["q_re"][b], r["q_im"][b]) for b in range(4)] for r in steady], dtype=np.float64)
    s8 = np.linalg.svd(X8, compute_uv=False)
    s4 = np.linalg.svd(X4_abs, compute_uv=False)
    r2_8d = float((s8[0] ** 2 + s8[1] ** 2) / max(np.sum(s8 ** 2), 1e-30)) if len(s8) >= 2 else 1.0
    r2_4d = float((s4[0] ** 2 + s4[1] ** 2) / max(np.sum(s4 ** 2), 1e-30)) if len(s4) >= 2 else 1.0

    def max_angular_span_deg(X: np.ndarray) -> float:
        norms = np.linalg.norm(X, axis=1, keepdims=True)
        norms = np.where(norms > 1e-30, norms, 1.0)
        U = X / norms
        dots = np.clip(U @ U[0], -1.0, 1.0)
        return float(np.degrees(np.max(np.arccos(dots))))

    def unwrap_and_stats(angles: list[float]) -> tuple[list[float], dict]:
        unwrapped = [angles[0]]
        diffs = []
        for a, b in zip(angles[:-1], angles[1:]):
            d = ((b - a + 180.0) % 360.0) - 180.0
            diffs.append(d)
            unwrapped.append(unwrapped[-1] + d)
        abs_d = [abs(x) for x in diffs]
        max_j = float(max(abs_d)) if abs_d else 0.0
        # Check sign reversals in steady diffs
        pos_cnt = sum(1 for x in diffs if x > 1e-6)
        neg_cnt = sum(1 for x in diffs if x < -1e-6)
        return unwrapped, {
            "max_jump_deg": round(max_j, 4),
            "median_jump_deg": round(float(np.median(abs_d)), 4) if abs_d else 0.0,
            "unambiguous_lt_180": bool(max_j < 179.0),
            "gt_90_count": int(sum(1 for x in abs_d if x > 90.0)),
            "net_unwrapped_deg": round(float(unwrapped[-1] - unwrapped[0]), 4),
            "min_unwrapped_deg": round(float(min(unwrapped)), 4),
            "max_unwrapped_deg": round(float(max(unwrapped)), 4),
            "pos_steps": int(pos_cnt),
            "neg_steps": int(neg_cnt),
        }

    ang_q0 = [r["theta_q0_deg"] for r in traj_rows]
    ang_rel = [r["rel_q1_q0_deg"] for r in traj_rows]
    unw_q0, st_q0_all = unwrap_and_stats(ang_q0)
    _, st_q0_10p = unwrap_and_stats(ang_q0[10:])
    unw_rel, st_rel_all = unwrap_and_stats(ang_rel)
    _, st_rel_10p = unwrap_and_stats(ang_rel[10:])

    sub_bg = [(idx, r["bg_011_over_022"]) for idx, r in enumerate(traj_rows) if idx >= 10]
    t_min_bg, v_min_bg = min(sub_bg, key=lambda x: x[1])
    t_max_bg, v_max_bg = max(sub_bg, key=lambda x: x[1])

    return {
        "uncentered_svd_8d_top2_frac_tau10p": round(r2_8d, 8),
        "uncentered_svd_8d_svals_tau10p": [round(float(x), 6) for x in s8[:4]],
        "angular_span_8d_deg_tau10p": round(max_angular_span_deg(X8), 4),
        "uncentered_svd_4d_abs_top2_frac_tau10p": round(r2_4d, 8),
        "angular_span_4d_abs_deg_tau10p": round(max_angular_span_deg(X4_abs), 4),
        "winding_theta_q0_all": st_q0_all,
        "winding_theta_q0_tau10p": st_q0_10p,
        "winding_rel_q1_q0_all": st_rel_all,
        "winding_rel_q1_q0_tau10p": st_rel_10p,
        "unwrapped_rel_q1_q0_deg": [round(x, 4) for x in unw_rel],
        "unwrapped_theta_q0_deg": [round(x, 4) for x in unw_q0],
        "bg_011_min_tau": int(t_min_bg),
        "bg_011_min_val": round(float(v_min_bg), 6),
        "bg_011_max_tau": int(t_max_bg),
        "bg_011_max_val": round(float(v_max_bg), 6),
    }


def run_series_1A(h_unit, m8_unit, active_ac, probe_b, log) -> dict:
    log("\n================ Series 1A: Hurwitz 4-Stage Waveform Preservation (3 amplitudes x 2 prec) ================")
    sdir = os.path.join(OUT_BASE, "series_1A_hurwitz")
    os.makedirs(sdir, exist_ok=True)
    res = {}
    for d, label in [(1, "R1"), (2, "C2"), (4, "H4"), (8, "O8")]:
        pr = build_hurwitz_probe(d, m8_unit, active_ac, probe_b)
        for estr, ef in [("8/100", 0.08), ("16/100", 0.16), ("32/100", 0.32)]:
            tag = f"{label}_eps{ef:.2f}"
            init_p = os.path.join(sdir, f"init_{tag}.tri2")
            write_superposed_init(init_p, h_unit, pr, estr)
            cres = {}
            for prec in (256, 512):
                odir = os.path.join(sdir, f"{tag}_p{prec}")
                run_engine([
                    "--init-file", init_p, "--prec", str(prec), "--steps", "200",
                    "--threads", "10", "--save-steps", "0,10,40,200", "--out-dir", odir
                ])
                a0, _, _ = load_complex_or_real_array(os.path.join(odir, "states", "state_tau_000000.tri2"))
                T0 = a0.reshape(8, 8, 8, 8, 8, 8).transpose(0, 2, 4, 1, 3, 5)
                u0, _, _ = np.linalg.svd(T0[:, :, :, :, probe_b, :].reshape(512, -1), full_matrices=False)
                snaps = {}
                for tau in (0, 10, 40, 200):
                    at, nz, dom = load_complex_or_real_array(os.path.join(odir, "states", f"state_tau_{tau:06d}.tri2"))
                    Tt = at.reshape(8, 8, 8, 8, 8, 8).transpose(0, 2, 4, 1, 3, 5)
                    prt = Tt[:, :, :, :, probe_b, :]
                    u_pr, s_pr, _ = np.linalg.svd(prt.reshape(512, -1), full_matrices=False)
                    r1 = float((s_pr[0] ** 2) / np.sum(s_pr ** 2))
                    init_ov = float(abs(np.vdot(u_pr[:, 0], u0[:, 0])))
                    pr_e = prt.real ** 2 + prt.imag ** 2
                    tot = float(np.sum(pr_e))
                    in_sub = float(np.sum(pr_e[:d, :d, :d])) / tot if tot > 0 else 0.0
                    snaps[str(tau)] = {"nz": nz, "dom": dom, "r1": round(r1, 6), "init_ov": round(init_ov, 6), "in_sub": round(in_sub, 6), "E_pr": round(tot, 6)}
                cres[f"prec{prec}"] = snaps
            d256 = abs(cres["prec512"]["200"]["init_ov"] - cres["prec256"]["200"]["init_ov"])
            cres["tau200_init_ov_diff_256v512"] = d256
            res[tag] = cres
            r40, r200 = cres["prec512"]["40"], cres["prec512"]["200"]
            log("%-14s | ov(40->200)=%.4f->%.4f | in_sub=%.4f->%.4f | r1=%.4f | d256=%.1e" % (
                tag, r40["init_ov"], r200["init_ov"], r40["in_sub"], r200["in_sub"], r200["r1"], d256
            ))
    return res


def run_series_1B(h_unit, m8_unit, active_ac, probe_b, log) -> dict:
    log("\n================ Series 1B: 1P Real H4 Strong-Coupling Sweep & Critical Point eps_c ================")
    sdir = os.path.join(OUT_BASE, "series_1B_strong_coupling")
    os.makedirs(sdir, exist_ok=True)
    p_h4 = build_hurwitz_probe(4, m8_unit, active_ac, probe_b)

    eps_vals = [0.00, 0.05, 0.10, 0.16, 0.22, 0.27, 0.35, 0.50, 0.70,
                0.72, 0.74, 0.76, 0.78, 0.80, 0.82, 0.84, 0.86, 0.88,
                0.90, 1.00, 1.20, 1.50, 2.00]
    res = {}

    def eval_one(ef: float) -> dict:
        ei = int(round(ef * 100))
        estr = f"{ei}/100"
        tag = f"eps{ei:03d}"
        init_p = os.path.join(sdir, f"init_{tag}.tri2")
        write_superposed_init(init_p, h_unit, p_h4, estr)
        cres = {}
        for prec in (256, 512):
            odir = os.path.join(sdir, f"{tag}_p{prec}")
            run_engine([
                "--init-file", init_p, "--prec", str(prec), "--steps", "100",
                "--threads", "10", "--save-steps", "40,100", "--out-dir", odir
            ])
            r40 = decompose_state(os.path.join(odir, "states", "state_tau_000040.tri2"), compute_tri_flag=True)
            r100 = decompose_state(os.path.join(odir, "states", "state_tau_000100.tri2"), compute_tri_flag=True)
            cres[f"prec{prec}"] = {"tau40": r40, "tau100": r100, "diff_40_100_norm_Tri": abs(r100["norm_Tri_T"] - r40["norm_Tri_T"])}
        r5 = cres["prec512"]["tau100"]
        r2 = cres["prec256"]["tau100"]
        d256 = abs(r5["norm_Tri_T"] - r2["norm_Tri_T"])
        d40_100 = cres["prec512"]["diff_40_100_norm_Tri"]
        cres["d256_norm_Tri_tau100"] = d256
        log("eps=%.2f | dom=%3d | t=%.6f R=%.6f Q=%.6f | t+R=%.8f | ||Tri||=%.8f (d40_100=%.1e) | 64e=%d/%d | d256=%.1e" % (
            ef, r5["dom_nz"], r5["t"], r5["R"], r5["Q"], r5["t_plus_R"],
            r5["norm_Tri_T"], d40_100, r5["bg_64edge_n_high"], r5["bg_64edge_n_low"], d256
        ))
        return cres

    prev_ef, prev_dom, prev_tri = None, None, None
    brackets = []
    for ef in eps_vals:
        cres = eval_one(ef)
        res[f"{ef:.2f}"] = cres
        dom = cres["prec512"]["tau100"]["dom_nz"]
        tri = cres["prec512"]["tau100"]["norm_Tri_T"]
        if prev_dom is not None and (dom != prev_dom or abs(tri - prev_tri) > 0.005):
            if (ef - prev_ef) > 0.015:
                brackets.append((prev_ef, ef))
        prev_ef, prev_dom, prev_tri = ef, dom, tri

    for b0, b1 in brackets:
        mid = round(0.5 * (b0 + b1), 2)
        if f"{mid:.2f}" not in res:
            log(f"--- Refining transition bracket ({b0:.2f}, {b1:.2f}) at eps={mid:.2f} ---")
            res[f"{mid:.2f}"] = eval_one(mid)

    return res


def run_series_1C(h_unit, m8_unit, active_ac, probe_b, keep_1step_states: bool, log) -> dict:
    log("\n================ Series 1C: Asymmetric Imag Matrix (1-step tau=0..400 + long tau=4000) ================")
    sdir = os.path.join(OUT_BASE, "series_1C_asym_matrix")
    os.makedirs(sdir, exist_ok=True)
    p_h4 = build_hurwitz_probe(4, m8_unit, active_ac, probe_b)

    slice_refs = {}
    for B_idx in range(4):
        triples = [(A, B_idx, C, O8[A][B_idx][C]) for A in range(4) for C in range(4) if O8[A][B_idx][C] != 0]
        d_map = build_outer_subset_probe(triples, m8_unit, active_ac, probe_b)
        arr = np.zeros((64, 64, 64), dtype=np.complex128)
        for (i, j, k), v in d_map.items():
            arr[i, j, k] = float(v)
        arr /= np.linalg.norm(arr)
        slice_refs[B_idx] = arr.ravel()
    aux_refs = build_aux_refs(m8_unit, active_ac, slice_refs)  # rev 3
    block_refs = build_block_refs(m8_unit, active_ac)  # rev 4

    triples_B1 = [(A, 1, C, O8[A][1][C]) for A in range(4) for C in range(4) if O8[A][1][C] != 0]
    p_B1 = build_outer_subset_probe(triples_B1, m8_unit, active_ac, probe_b)

    matrix = [
        ("amp_weak_2to1_p90",   "8/100",   "4/100",   90, True),
        ("amp_base_2to1_p90",   "16/100",  "8/100",   90, True),
        ("amp_strong_2to1_p90", "32/100",  "16/100",  90, True),
        ("ratio_4to1_p90",      "16/100",  "4/100",   90, False),
        ("ratio_1to1_p90",      "16/100",  "16/100",  90, True),
        ("strong_phase_ref",    "100/100", "20/100",  90, False),
        ("phi_0deg",            "16/100",  "8/100",    0, False),
        ("phi_30deg",           "16/100",  "8/100",   30, False),
        ("phi_45deg",           "16/100",  "8/100",   45, False),
        ("phi_60deg",           "16/100",  "8/100",   60, True),
        ("phi_120deg",          "16/100",  "8/100",  120, False),
        ("phi_180deg",          "16/100",  "8/100",  180, False),
        ("phi_m90deg",          "16/100",  "8/100",  -90, False),
    ]

    res = {}
    for tag, ere_s, eim_s, phi_deg, do_long in matrix:
        with mpmath.workprec(600):
            a, b = ere_s.split("/")
            ere = mpmath.mpf(a) / mpmath.mpf(b)
            a, b = eim_s.split("/")
            eim = mpmath.mpf(a) / mpmath.mpf(b)
            rad = mpmath.mpf(phi_deg) * mpmath.pi / 180
            c_ph = mpmath.cos(rad)
            s_ph = mpmath.sin(rad)
            r_ex = [(p_h4, ere)]
            i_ex = []
            if abs(c_ph) > mpmath.mpf("1e-50"):
                r_ex.append((p_B1, eim * c_ph))
            if abs(s_ph) > mpmath.mpf("1e-50"):
                i_ex.append((p_B1, eim * s_ph))

        init_p = os.path.join(sdir, f"init_{tag}.tri2")
        write_real_init(init_p, h_unit, r_ex)
        iargs = build_imag_args(i_ex)

        od512 = os.path.join(sdir, f"{tag}_1step_p512")
        run_engine([
            "--init-file", init_p, *iargs, "--prec", "512", "--steps", "400",
            "--threads", "10", "--save-every", "1", "--out-dir", od512
        ])
        od256 = os.path.join(sdir, f"{tag}_check_p256")
        run_engine([
            "--init-file", init_p, *iargs, "--prec", "256", "--steps", "400",
            "--threads", "10", "--save-steps", "0,10,40,100,200,280,340,400", "--out-dir", od256
        ])

        tr_512 = tbio.load_trajectory(os.path.join(od512, "trajectory.tsv"))
        eff_series = [0.0]
        for tau in range(1, 401):
            eff_series.append(2.0 ** (tr_512[tau]["k_tri"] + tr_512[tau]["norm_log2"] - 3.0 * tr_512[tau - 1]["norm_log2"]))

        traj_rows = []
        blk_rows = []  # rev 4
        for tau in range(401):
            sp = os.path.join(od512, "states", f"state_tau_{tau:06d}.tri2")
            traj_rows.append(extract_step_observables(sp, probe_b, slice_refs, aux_refs))
            if tag in BLOCK_READOUT_TAGS:  # rev 4
                blk_rows.append(extract_block_readout(sp, probe_b, block_refs))

        stats = analyze_uncentered_svd_and_winding(traj_rows)
        r256_200 = extract_step_observables(os.path.join(od256, "states", "state_tau_000200.tri2"), probe_b, slice_refs, aux_refs)
        r256_400 = extract_step_observables(os.path.join(od256, "states", "state_tau_000400.tri2"), probe_b, slice_refs, aux_refs)
        d256_200 = abs(traj_rows[200]["bg_011_over_022"] - r256_200["bg_011_over_022"])
        d256_400 = abs(traj_rows[400]["bg_011_over_022"] - r256_400["bg_011_over_022"])

        hp340 = highprec_imag_frac_mpmath(os.path.join(od512, "states", "state_tau_000340.tri2"), probe_b)
        hp400 = highprec_imag_frac_mpmath(os.path.join(od512, "states", "state_tau_000400.tri2"), probe_b)
        hp400_256 = highprec_imag_frac_mpmath(os.path.join(od256, "states", "state_tau_000400.tri2"), probe_b)

        # Prune non-milestone 1-step .tri2 files unless --keep-1step-states is set
        if not keep_1step_states:
            for tau in range(401):
                if tau not in KEEP_MILESTONES_1STEP:
                    sp = os.path.join(od512, "states", f"state_tau_{tau:06d}.tri2")
                    if os.path.exists(sp):
                        os.remove(sp)

        entry = {
            "params": {"eps_re": ere_s, "eps_im": eim_s, "phi0_deg": phi_deg},
            "stats_1step": stats,
            "d256_bg011_tau200": d256_200,
            "d256_bg011_tau400": d256_400,
            "hp_lock_tau340_p512": hp340,
            "hp_lock_tau400_p512": hp400,
            "hp_lock_tau400_p256": hp400_256,
            "eff_tri_tau280": eff_series[280],
            "eff_tri_tau400": eff_series[400],
            "traj_1step_compact": {
                "bg_011_over_022": [round(r["bg_011_over_022"], 7) for r in traj_rows],
                "pr_03s": [round(r["pr_03s"], 7) for r in traj_rows],
                "pr_im_frac": [round(r["pr_im_frac"], 7) for r in traj_rows],
                "q_norm": [round(r["q_norm"], 7) for r in traj_rows],
                "eff_tri_norm": [round(x, 8) for x in eff_series],
                "norm_log2": [round(float(tr_512[t]["norm_log2"]), 8) for t in range(401)],
                "theta_q0_deg": [round(r["theta_q0_deg"], 4) for r in traj_rows],
                "rel_q1_q0_deg": [round(r["rel_q1_q0_deg"], 4) for r in traj_rows],
                "q_re": [[round(x, 7) for x in r["q_re"]] for r in traj_rows],
                "q_im": [[round(x, 7) for x in r["q_im"]] for r in traj_rows],
            },
            # rev 3: unrounded per-step fields for the center-phase readout, and the same fields from the 256-bit check run
            "traj_1step_aux": {k: [r[k] for r in traj_rows] for k in AUX_KEYS},
            "aux_check_p256": {"200": {k: r256_200[k] for k in AUX_KEYS}, "400": {k: r256_400[k] for k in AUX_KEYS}},
        }

        if blk_rows:  # rev 4
            blk_file = f"{tag}_block_readout_1step_p512.npz"
            blk_arr = np.stack(blk_rows)
            np.savez_compressed(os.path.join(sdir, blk_file), data=blk_arr)  # rev 5: compressed, same values
            entry["block_readout_1step"] = {"file": blk_file, "shape": list(blk_arr.shape),
                                            "axes": ["tau", "A", "B", "C", "field"], "fields": list(BLOCK_FIELDS)}

        if do_long:
            long_steps = [340, 400, 500, 1000, 2000, 3000, 4000]
            l_str = ",".join(str(s) for s in long_steps)
            odL512 = os.path.join(sdir, f"{tag}_long4000_p512")
            odL256 = os.path.join(sdir, f"{tag}_long4000_p256")
            run_engine([
                "--init-file", init_p, *iargs, "--prec", "512", "--steps", "4000",
                "--threads", "10", "--save-steps", l_str, "--out-dir", odL512
            ])
            run_engine([
                "--init-file", init_p, *iargs, "--prec", "256", "--steps", "4000",
                "--threads", "10", "--save-steps", "1000,4000", "--out-dir", odL256
            ])
            long_info = {}
            trL = tbio.load_trajectory(os.path.join(odL512, "trajectory.tsv"))
            for s in long_steps:
                spL = os.path.join(odL512, "states", f"state_tau_{s:06d}.tri2")
                ob = extract_step_observables(spL, probe_b, slice_refs, aux_refs)
                hp = highprec_imag_frac_mpmath(spL, probe_b)
                eff_s = 2.0 ** (trL[s]["k_tri"] + trL[s]["norm_log2"] - 3.0 * trL[s - 1]["norm_log2"])
                row_l = {
                    "bg_011_over_022": ob["bg_011_over_022"],
                    "pr_03s": ob["pr_03s"],
                    "theta_q0_deg": ob["theta_q0_deg"],
                    "rel_q1_q0_deg": ob["rel_q1_q0_deg"],
                    "eff_tri_norm": eff_s,
                    "hp_lock_p512": hp,
                    "aux": {k: ob[k] for k in AUX_KEYS},  # rev 3
                }
                if s in (1000, 4000):
                    sp256 = os.path.join(odL256, "states", f"state_tau_{s:06d}.tri2")
                    ob256 = extract_step_observables(sp256, probe_b, slice_refs, aux_refs)
                    row_l["aux_p256"] = {k: ob256[k] for k in AUX_KEYS}  # rev 3
                    row_l["hp_lock_p256"] = highprec_imag_frac_mpmath(sp256, probe_b)
                    row_l["d256_bg011"] = abs(ob["bg_011_over_022"] - ob256["bg_011_over_022"])
                long_info[str(s)] = row_l
            entry["long4000"] = long_info

        res[tag] = entry
        l400_str = "N/A(real)" if hp400["pr_abs_diff_0p5_log10"] is None else f"{hp400['pr_abs_diff_0p5_log10']:.1f}"
        log("%-20s | min011=%.5f@%3d | svd8=%.4f(span=%5.1f) | max_dth=%6.2f | eff=%.5f->%.5f | lock400=%s | d256=%.1e" % (
            tag, stats["bg_011_min_val"], stats["bg_011_min_tau"],
            stats["uncentered_svd_8d_top2_frac_tau10p"], stats["angular_span_8d_deg_tau10p"],
            stats["winding_rel_q1_q0_tau10p"]["max_jump_deg"],
            eff_series[280], eff_series[400], l400_str, max(d256_200, d256_400)
        ))
    return res


def run_series_1D(h_unit, m8_unit, active_ac, probe_b, log) -> dict:
    log("\n================ Series 1D: 3-Axis Vector & Lattice Anisotropy (5 dirs x 3 amps x 2 prec) ================")
    sdir = os.path.join(OUT_BASE, "series_1D_3axis")
    os.makedirs(sdir, exist_ok=True)
    p_h4 = build_hurwitz_probe(4, m8_unit, active_ac, probe_b)

    p_im_axes = {}
    for B_ax in (1, 2, 3):
        tr = [(A, B_ax, C, O8[A][B_ax][C]) for A in range(4) for C in range(4) if O8[A][B_ax][C] != 0]
        p_im_axes[B_ax] = build_outer_subset_probe(tr, m8_unit, active_ac, probe_b)

    amps = [("8/100", "4/100", "weak"), ("16/100", "8/100", "base"), ("32/100", "16/100", "strong")]
    res = {}
    for ere_s, aim_s, alabel in amps:
        with mpmath.workprec(600):
            a, b = ere_s.split("/")
            ere = mpmath.mpf(a) / mpmath.mpf(b)
            a, b = aim_s.split("/")
            anorm = mpmath.mpf(a) / mpmath.mpf(b)
            inv_s2 = anorm / mpmath.sqrt(2)
            inv_s3 = anorm / mpmath.sqrt(3)
            dirs = [
                ("v_100", (anorm, mpmath.mpf(0), mpmath.mpf(0))),
                ("v_010", (mpmath.mpf(0), anorm, mpmath.mpf(0))),
                ("v_110", (inv_s2, inv_s2, mpmath.mpf(0))),
                ("v_340", (anorm * 3 / 5, anorm * 4 / 5, mpmath.mpf(0))),
                ("v_111", (inv_s3, inv_s3, inv_s3)),
            ]
        init_re = os.path.join(sdir, f"init_re_{alabel}.tri2")
        write_real_init(init_re, h_unit, [(p_h4, ere)])

        for dname, (a1, a2, a3) in dirs:
            tag = f"{alabel}_{dname}"
            extras = []
            if a1 != 0: extras.append((p_im_axes[1], a1))
            if a2 != 0: extras.append((p_im_axes[2], a2))
            if a3 != 0: extras.append((p_im_axes[3], a3))
            iargs = build_imag_args(extras)
            cres = {}
            for prec in (256, 512):
                odir = os.path.join(sdir, f"{tag}_p{prec}")
                run_engine([
                    "--init-file", init_re, *iargs, "--prec", str(prec), "--steps", "200",
                    "--threads", "10", "--save-steps", "40,200", "--out-dir", odir
                ])
                p40 = os.path.join(odir, "states", "state_tau_000040.tri2")
                p200 = os.path.join(odir, "states", "state_tau_000200.tri2")
                cres[f"prec{prec}"] = {
                    "tau40": decompose_state(p40, compute_tri_flag=True),
                    "tau200": decompose_state(p200, compute_tri_flag=True),
                    "prof40": measure_3axis_bg_profile(p40),
                    "prof200": measure_3axis_bg_profile(p200),
                }
            r5 = cres["prec512"]["tau200"]
            r2 = cres["prec256"]["tau200"]
            p5 = cres["prec512"]["prof200"]
            d256 = abs(r5["R"] - r2["R"])
            cres["d256_R_tau200"] = d256
            res[tag] = cres
            log("%-14s | ||Tri||=%.8f | t=%.6f R=%.6f | d=(%+.5f, %+.5f, %+.5f) | d256=%.1e" % (
                tag, r5["norm_Tri_T"], r5["t"], r5["R"], p5["d_B1"], p5["d_B2"], p5["d_B3"], d256
            ))
    return res


def main():
    ap = argparse.ArgumentParser(description="Run Paper 1 precision measurement series (1A, 1B, 1C, 1D).")
    ap.add_argument("--series", default="all", choices=["all", "1A", "1B", "1C", "1D"], help="Which series to run")
    ap.add_argument("--keep-1step-states", action="store_true", help="Keep all 401 intermediate .tri2 files (~1.1 GB)")
    args = ap.parse_args()

    os.makedirs(OUT_BASE, exist_ok=True)
    t0 = time.time()
    lines = []

    def log(s: str = ""):
        lines.append(s)
        print(s, flush=True)

    h_unit, m8_unit, active_ac, probe_b = extract_H_and_M8(H_SRC)
    log(f"Paper 1 Precision Measurement (rev 3) | active_ac={active_ac}, probe_b={probe_b}, series={args.series}")

    summary = {"generated_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()), "series": args.series}
    if args.series in ("all", "1A"):
        summary["series_1A"] = run_series_1A(h_unit, m8_unit, active_ac, probe_b, log)
    if args.series in ("all", "1B"):
        summary["series_1B"] = run_series_1B(h_unit, m8_unit, active_ac, probe_b, log)
    if args.series in ("all", "1C"):
        summary["series_1C"] = run_series_1C(h_unit, m8_unit, active_ac, probe_b, args.keep_1step_states, log)
    if args.series in ("all", "1D"):
        summary["series_1D"] = run_series_1D(h_unit, m8_unit, active_ac, probe_b, log)

    summary["elapsed_sec"] = round(time.time() - t0, 2)
    log(f"\nTotal elapsed: {summary['elapsed_sec']}s")

    suffix = "" if args.series == "all" else f"_{args.series}"
    json_p = os.path.join(OUT_BASE, f"summary{suffix}.json")
    txt_p = os.path.join(OUT_BASE, f"report{suffix}.txt")
    with open(json_p, "w", encoding="utf-8") as f:
        json.dump(summary, f, indent=2, ensure_ascii=False)
    with open(txt_p, "w", encoding="utf-8") as f:
        f.write("\n".join(lines) + "\n")
    print(f"Saved -> {json_p} and {txt_p}", flush=True)


if __name__ == "__main__":
    main()
