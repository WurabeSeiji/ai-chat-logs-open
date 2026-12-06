#!/usr/bin/env python3
"""
Standalone Reproduction Script: N=64 Curvature Decomposition, H4 Amplitude Sweep, and r/t Analysis (2026-12-06).

=============================================================================
EXACT DEFINITIONS OF B0, dB, AND P (used for Notice 1 verification)
=============================================================================
Let T be a unit-Frobenius-norm N=64 tensor (||T||_F = 1), reshaped into 6 indices
T6[A, B, C, a, b, c] where outer (A, B, C) in {0..7}^3 and inner (a, b, c) in {0..7}^3
via i = 8*A + a, j = 8*B + b, k = 8*C + c.

1. Orthogonal channel split (by inner index b):
   - Background channel B:
       B6[A,B,C,a,b,c] = T6[A,B,C,a,b,c]  if b in {0, 1}, else 0.
   - Particle (probe) channel P:
       P6[A,B,C,a,b,c] = T6[A,B,C,a,b,c]  if b not in {0, 1} (here b in {4, 5}), else 0.
   Since {0,1} and {4,5} are disjoint, <B, P> = 0 and ||B||_F^2 + ||P||_F^2 = 1.

2. Orthogonal projection of B onto uniform O8 outer structure:
   Let O8_hat in R^{8x8x8} be the unit-Frobenius-norm octonion multiplication table
   (64 nonzero entries of magnitude 1/8, ||O8_hat||_F = 1).
   Viewing B6 as a matrix B_mat in C^{512 x 512} (rows: outer (A,B,C), cols: inner (a,b,c)):
   - Uniform background part B0 (rank-1 outer projection onto span(O8_hat)):
       B0_mat = |O8_hat><O8_hat| B_mat
   - Distorted background part dB (orthogonal complement in background channel):
       dB_mat = B_mat - B0_mat = (I - |O8_hat><O8_hat|) B_mat
   By construction, <B0, dB> = 0, <B0, P> = 0, <dB, P> = 0, so:
       t^2 + R^2 + Q^2 = 1,  where t = ||B0||_F, R = ||dB||_F, Q = ||P||_F.

Note: From these definitions and ||T||_F = 1 alone, ONLY t^2 + R^2 + Q^2 = 1 follows;
t + R = 1 (equivalently 2*R*t = Q^2) does NOT follow automatically from the definition.
This script explicitly checks both the 64-edge amplitude spectrum of B in H4 real states
and the non-equality t + R != 1 in H4-B states.
=============================================================================

Inputs (existing 512-bit runs under unified_engine_v2/bigexp_v0_1/runs/):
  - n64_long_20000/C1_natural_case2_20000_p512/
  - h4_asym_imag_v1/{H4_A_ctrl_real, H4_B_long4000, H4_C_shift_e4_imag}_p512/
  - localized_asym_imag_v1/CaseA_ctrl_real_p512/
  - sep_test_h4_eps/run_{0,5_100,10_100,16_100,22_100,27_100,35_100}_p512/

Outputs:
  - runs/repro_20261206_curvature_rt/summary.json
  - runs/repro_20261206_curvature_rt/report.txt
"""

from __future__ import annotations
import json
import math
import os
import sys
import time
import numpy as np

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
REF_DIR = "/Users/kiharahanakira/GitHub/ai-chat-logs-open/次元の生成構造/三次元正方配列の積と自己無撞着_20261127"

sys.path.insert(0, SCRIPT_DIR)
sys.path.insert(0, REF_DIR)

import tri_bigexp_io as tbio
from bm_product_algebra_tables_v0 import make_mult_table
from run_and_analyze_localized_asym_imag import load_complex_or_real_array

RUNS_DIR = os.path.join(SCRIPT_DIR, "runs")
OUT_DIR = os.path.join(RUNS_DIR, "repro_20261206_curvature_rt")

O8 = np.array(make_mult_table(8), dtype=np.float64)
O8_U = O8 / np.linalg.norm(O8)


def tri_prod(T: np.ndarray) -> np.ndarray:
    """Exact Tri(T)_{ijk} = sum_{p,q,r} T_{ipq} T_{qjr} T_{rpk}."""
    A = np.einsum("ipq,qjr->ipjr", T, T, optimize=True)
    return np.einsum("ipjr,rpk->ijk", A, T, optimize=True)


def decompose_state(path: str, compute_tri_flag: bool = True) -> dict:
    """Decompose unit-norm N=64 state into B0, dB, P and optionally compute Tri curvature."""
    T, nz, dom = load_complex_or_real_array(path)
    T6 = T.reshape(8, 8, 8, 8, 8, 8).transpose(0, 2, 4, 1, 3, 5)
    B6 = np.zeros_like(T6)
    B6[:, :, :, :, [0, 1], :] = T6[:, :, :, :, [0, 1], :]
    P6 = T6 - B6

    B_mat = B6.reshape(512, 512)
    coef = O8_U.ravel().conj() @ B_mat
    B0_mat = np.outer(O8_U.ravel(), coef)
    dB_mat = B_mat - B0_mat

    e_B0 = float(np.sum(np.abs(B0_mat) ** 2))
    e_dB = float(np.sum(np.abs(dB_mat) ** 2))
    e_P = float(np.sum(np.abs(P6) ** 2))
    t_val = math.sqrt(e_B0)
    R_val = math.sqrt(e_dB)
    Q_val = math.sqrt(e_P)

    # Outer 64-edge amplitudes in background (scaled so uniform unit O8 has amplitude 1.0 per edge)
    edge_bg_e = np.sum(B6.real ** 2 + B6.imag ** 2, axis=(3, 4, 5))
    o8_nz_mask = O8 != 0
    # Each of 64 edges in uniform unit O8 has energy 1/64 -> scaled amplitude sqrt(64 * edge_e)
    edge_amps = np.sqrt(64.0 * edge_bg_e[o8_nz_mask])
    edge_amp_min = float(np.min(edge_amps))
    edge_amp_max = float(np.max(edge_amps))
    # Count how many of 64 edges are near max vs near min
    mid = 0.5 * (edge_amp_min + edge_amp_max)
    n_high = int(np.sum(edge_amps >= mid))
    n_low = int(np.sum(edge_amps < mid))

    v_011 = float(edge_bg_e[0, 1, 1] / edge_bg_e[0, 2, 2]) if edge_bg_e[0, 2, 2] > 0 else 1.0
    v_044 = float(edge_bg_e[0, 4, 4] / edge_bg_e[0, 2, 2]) if edge_bg_e[0, 2, 2] > 0 else 1.0
    pr_e = P6.real ** 2 + P6.imag ** 2
    s03 = float(np.sum(pr_e[:4])) / max(float(np.sum(pr_e)), 1e-30)

    out = {
        "path": path,
        "nz": nz,
        "dom_nz": dom,
        "e_B0": e_B0,
        "e_dB": e_dB,
        "e_P": e_P,
        "t": t_val,
        "R": R_val,
        "Q": Q_val,
        "t_plus_R": t_val + R_val,
        "t_plus_R_minus_1": (t_val + R_val) - 1.0,
        "two_R_t_minus_Q2": 2.0 * R_val * t_val - e_P,
        "R_over_t": R_val / t_val if t_val > 0 else 0.0,
        "Q_over_t": Q_val / t_val if t_val > 0 else 0.0,
        "r_tot_over_t": math.sqrt(e_dB + e_P) / t_val if t_val > 0 else 0.0,
        "abs_1_minus_011": abs(1.0 - v_011),
        "abs_1_minus_044": abs(1.0 - v_044),
        "abs_05_minus_03s": abs(0.5 - s03),
        "bg_64edge_amp_min": edge_amp_min,
        "bg_64edge_amp_max": edge_amp_max,
        "bg_64edge_n_high": n_high,
        "bg_64edge_n_low": n_low,
    }

    if compute_tri_flag:
        B = B6.transpose(0, 3, 1, 4, 2, 5).reshape(64, 64, 64)
        Tri_T = tri_prod(T)
        Tri_B = tri_prod(B)
        Tri_T6 = Tri_T.reshape(8, 8, 8, 8, 8, 8).transpose(0, 2, 4, 1, 3, 5)
        Tri_B6 = Tri_B.reshape(8, 8, 8, 8, 8, 8).transpose(0, 2, 4, 1, 3, 5)
        Tri_T_bg = Tri_T6[:, :, :, :, [0, 1], :]
        Tri_T_pr = Tri_T6[:, :, :, :, [4, 5], :]
        n_T = float(np.linalg.norm(Tri_T))
        n_bg = float(np.linalg.norm(Tri_T_bg))
        n_pr = float(np.linalg.norm(Tri_T_pr))
        n_B_only = float(np.linalg.norm(Tri_B))
        n_cross = float(np.linalg.norm(Tri_T_bg - Tri_B6[:, :, :, :, [0, 1], :]))
        out.update({
            "norm_Tri_T": n_T,
            "R_sq_from_Tri": 1.0 / n_T if n_T > 0 else 0.0,
            "norm_Tri_bg": n_bg,
            "norm_Tri_B_only": n_B_only,
            "norm_Tri_cross_bg": n_cross,
            "norm_Tri_pr": n_pr,
            "Tri_bg_sq_frac": (n_bg / n_T) ** 2 if n_T > 0 else 0.0,
            "Tri_pr_sq_frac": (n_pr / n_T) ** 2 if n_T > 0 else 0.0,
        })
    return out


def main():
    os.makedirs(OUT_DIR, exist_ok=True)
    t0 = time.time()
    R0_sq = 64.0 / 3.0
    lines = []

    def log(s: str = ""):
        lines.append(s)
        print(s, flush=True)

    log("=== Reproduction Report: N=64 Curvature, H4 Sweep, r/t, and Notice 1 Check (2026-12-06) ===")
    log(f"Reference Vacuum: ||Tri(H)|| = 3/64 = {3/64:.8f}, R0^2 = 64/3 = {R0_sq:.6f}, R0 = 8/sqrt(3) = {math.sqrt(R0_sq):.6f}")
    log("")

    # ------------------------------------------------------------------
    # Section 1: Background R0' and 1-particle R'^2 from trajectory.tsv (21:25)
    # ------------------------------------------------------------------
    log("--- [1] Background R0' and 1-Particle R'^2 from 512-bit trajectory.tsv (tau=200) ---")
    traj_cases = [
        ("Vacuum H (long20000 C1)", os.path.join(RUNS_DIR, "n64_long_20000/C1_natural_case2_20000_p512/trajectory.tsv")),
        ("1P H4 real (eps=0.16)", os.path.join(RUNS_DIR, "h4_asym_imag_v1/H4_A_ctrl_real_p512/trajectory.tsv")),
        ("1P H4+e1_im (eps=0.16,0.08i)", os.path.join(RUNS_DIR, "h4_asym_imag_v1/H4_B_long4000_p512/trajectory.tsv")),
        ("1P H4+e4_im (eps=0.16,0.08i)", os.path.join(RUNS_DIR, "h4_asym_imag_v1/H4_C_shift_e4_imag_p512/trajectory.tsv")),
        ("1P R1 real (eps=0.16)", os.path.join(RUNS_DIR, "localized_asym_imag_v1/CaseA_ctrl_real_p512/trajectory.tsv")),
    ]
    sec1 = {}
    for label, p in traj_cases:
        tr = tbio.load_trajectory(p)
        s = min(len(tr) - 1, 200)
        eff = 2.0 ** (tr[s]["k_tri"] + tr[s]["norm_log2"] - 3.0 * tr[s - 1]["norm_log2"])
        r_sq = 1.0 / eff
        sec1[label] = {"path": p, "tau": s, "eff_tri_norm": eff, "R_sq": r_sq, "R": math.sqrt(r_sq), "dR_sq": r_sq - R0_sq}
        log("%-30s | tau=%4d | ||Tri||=%.8f | R^2=%.6f (dR^2=%+.6f) | R=%.6f" % (
            label, s, eff, r_sq, r_sq - R0_sq, math.sqrt(r_sq)))
    log("")

    # ------------------------------------------------------------------
    # Section 2: Curvature Decomposition of 1-Particle 512-bit States (21:30)
    # ------------------------------------------------------------------
    log("--- [2] Curvature Decomposition of 1-Particle 512-bit States ---")
    decomp_cases = [
        ("Vacuum H (tau=1000)", os.path.join(RUNS_DIR, "n64_long_20000/C1_natural_case2_20000_p512/states/state_tau_001000.tri2")),
        ("1P H4_A real (tau=200)", os.path.join(RUNS_DIR, "h4_asym_imag_v1/H4_A_ctrl_real_p512/states/state_tau_000200.tri2")),
        ("1P H4_B e1_im (tau=200)", os.path.join(RUNS_DIR, "h4_asym_imag_v1/H4_B_long4000_p512/states/state_tau_000200.tri2")),
        ("1P H4_B e1_im (tau=280 bot)", os.path.join(RUNS_DIR, "h4_asym_imag_v1/H4_B_long4000_p512/states/state_tau_000280.tri2")),
        ("1P H4_B e1_im (tau=1000)", os.path.join(RUNS_DIR, "h4_asym_imag_v1/H4_B_long4000_p512/states/state_tau_001000.tri2")),
        ("1P H4_C e4_im (tau=200)", os.path.join(RUNS_DIR, "h4_asym_imag_v1/H4_C_shift_e4_imag_p512/states/state_tau_000200.tri2")),
        ("1P R1 real (tau=200)", os.path.join(RUNS_DIR, "localized_asym_imag_v1/CaseA_ctrl_real_p512/states/state_tau_000200.tri2")),
    ]
    sec2 = {}
    for label, p in decomp_cases:
        r = decompose_state(p, compute_tri_flag=True)
        sec2[label] = r
        log("%-27s | B0^2=%.6f dB^2=%.2e P^2=%.6f | ||Tri||=%.8f (R^2=%.5f) | Tri_bg=%.6f (B_only=%.6f, cross=%.2e) Tri_pr=%.6f | t+R=%.6f" % (
            label, r["e_B0"], r["e_dB"], r["e_P"], r["norm_Tri_T"], r["R_sq_from_Tri"],
            r["norm_Tri_bg"], r["norm_Tri_B_only"], r["norm_Tri_cross_bg"], r["norm_Tri_pr"], r["t_plus_R"]
        ))
    log("")

    # ------------------------------------------------------------------
    # Section 3: 1-Particle H4 Real Amplitude Sweep eps=0..0.35 (21:35) + Notice 1 Edge Check
    # ------------------------------------------------------------------
    log("--- [3] 1-Particle H4 Real Amplitude Sweep (tau=40, 512-bit) + Notice 1 Verification ---")
    eps_specs = [("0", 0.0), ("5_100", 0.05), ("10_100", 0.10), ("16_100", 0.16), ("22_100", 0.22), ("27_100", 0.27), ("35_100", 0.35)]
    sec3 = {}
    for tag, ef in eps_specs:
        sp = os.path.join(RUNS_DIR, "sep_test_h4_eps", f"run_{tag}_p512", "states", "state_tau_000040.tri2")
        r = decompose_state(sp, compute_tri_flag=True)
        r["eps"] = ef
        r["dB_over_P4"] = (r["e_dB"] / (r["e_P"] ** 2)) if r["e_P"] > 0 else 0.0
        r["one_over_4t2"] = 1.0 / (4.0 * r["e_B0"]) if r["e_B0"] > 0 else 0.0
        r["Tri_pr_frac_over_P2"] = (r["Tri_pr_sq_frac"] / r["e_P"]) if r["e_P"] > 0 else 0.0
        sec3[f"{ef:.2f}"] = r
        log("eps=%.2f | B0^2=%.7f dB^2=%.3e P^2=%.7f | ||Tri||=%.8f | t+R=%.10f (diff=%+.2e) | 64-edges: max=%.8f (%d), min=%.8f (%d) | dB/P^4=%.6f vs 1/(4t^2)=%.6f" % (
            ef, r["e_B0"], r["e_dB"], r["e_P"], r["norm_Tri_T"],
            r["t_plus_R"], r["t_plus_R_minus_1"],
            r["bg_64edge_amp_max"], r["bg_64edge_n_high"], r["bg_64edge_amp_min"], r["bg_64edge_n_low"],
            r["dB_over_P4"], r["one_over_4t2"]
        ))
    log("")

    # ------------------------------------------------------------------
    # Section 4: r/t Ratios for H4-B (tau=20..4000) and H4 Sweep (21:56)
    # ------------------------------------------------------------------
    log("--- [4A] r/t Ratios for 1P H4 Real Sweep (tau=40, 512-bit) ---")
    for tag, ef in eps_specs[1:]:
        r = sec3[f"{ef:.2f}"]
        log("eps=%.2f | t=%.7f R=%.6f Q=%.6f | R/t=%.6f Q/t=%.6f 0.5*(Q/t)^2=%.6f | sqrt(R^2+Q^2)/t=%.6f" % (
            ef, r["t"], r["R"], r["Q"], r["R_over_t"], r["Q_over_t"], 0.5 * (r["Q_over_t"] ** 2), r["r_tot_over_t"]
        ))
    log("")

    log("--- [4B] r/t Ratios for 1P H4_B (tau=20..4000, 512-bit) ---")
    sec4b = {}
    for tau in [20, 60, 120, 200, 280, 340, 500, 1000, 2000, 4000]:
        sp = os.path.join(RUNS_DIR, "h4_asym_imag_v1", "H4_B_long4000_p512", "states", f"state_tau_{tau:06d}.tri2")
        r = decompose_state(sp, compute_tri_flag=False)
        sec4b[str(tau)] = r
        log("tau=%4d | t=%.7f R=%.6f t+R=%.6f | R/t=%.6f | |0.5-03s|/t=%.6f | |1-011|/t=%.6f" % (
            tau, r["t"], r["R"], r["t_plus_R"], r["R_over_t"],
            r["abs_05_minus_03s"] / r["t"], r["abs_1_minus_011"] / r["t"]
        ))

    elapsed = round(time.time() - t0, 3)
    log(f"\nElapsed: {elapsed}s")

    summary = {
        "generated_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "elapsed_sec": elapsed,
        "section1_R0_and_1P_traj": sec1,
        "section2_curvature_decomp": sec2,
        "section3_h4_amp_sweep": sec3,
        "section4b_h4b_rt": sec4b,
    }
    json_path = os.path.join(OUT_DIR, "summary.json")
    txt_path = os.path.join(OUT_DIR, "report.txt")
    with open(json_path, "w", encoding="utf-8") as f:
        json.dump(summary, f, indent=2, ensure_ascii=False)
    with open(txt_path, "w", encoding="utf-8") as f:
        f.write("\n".join(lines) + "\n")
    print(f"Saved -> {json_path} and {txt_path}", flush=True)


if __name__ == "__main__":
    main()
