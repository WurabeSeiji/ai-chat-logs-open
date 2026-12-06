#!/usr/bin/env python3
"""
Standalone Study: Reading xyzt / (E, p) / Gradients from N=64 512-bit Stationary States (2026-12-06).

Two decisive experiments (512-bit, no randomness):
  Experiment A (Strong-coupling horizon/limit check):
    1-particle real H4 at eps in {0.50, 0.70, 0.90, 1.00, 1.20, 1.50, 2.00} (tau=40, 200).
    Checks whether t = ||B0|| approaches 0 (horizon/limit) or undergoes critical phase transition
    when the 32-edge amplitude a approaches 0 (or turns negative).

  Experiment B (3-axis SO(3) isotropy & vector readout check):
    1-particle H4 (real eps=0.16) + 3-axis asymmetric imaginary vector alpha = (a1, a2, a3)
    with FIXED norm ||alpha|| = 0.08 across 5 directions:
      v_100 = (0.08, 0, 0)
      v_010 = (0, 0.08, 0)
      v_110 = (0.08/sqrt(2), 0.08/sqrt(2), 0)
      v_340 = (0.048, 0.064, 0)
      v_111 = (0.08/sqrt(3), 0.08/sqrt(3), 0.08/sqrt(3))
    Checks whether scalar invariants (||Tri||, t, R, Q) are SO(3)-rotationally invariant
    and whether the 3-axis background distortion vector (d1, d2, d3) faithfully tracks alpha.

Outputs:
  - runs/xyzt_and_3axis_readings_v1/summary.json
  - runs/xyzt_and_3axis_readings_v1/report.txt
"""

from __future__ import annotations
import json
import math
import os
import subprocess
import sys
import time
import mpmath
import numpy as np

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
REF_DIR = "/Users/kiharahanakira/GitHub/ai-chat-logs-open/次元の生成構造/三次元正方配列の積と自己無撞着_20261127"

sys.path.insert(0, SCRIPT_DIR)
sys.path.insert(0, REF_DIR)

from bm_product_algebra_tables_v0 import make_mult_table
from run_and_analyze_n64_stage2_3_probes import extract_H_and_M8, write_superposed_init, build_hurwitz_probe, ENGINE, H_SRC
from run_and_analyze_h4_asym_imag import build_outer_subset_probe
from run_and_analyze_h4b_plus_even import write_real_init, build_imag_args
from analyze_n64_curvature_rt_20261206 import decompose_state
from run_and_analyze_localized_asym_imag import load_complex_or_real_array

OUT_DIR = os.path.join(SCRIPT_DIR, "runs", "xyzt_and_3axis_readings_v1")


def measure_3axis_bg_profile(path: str) -> dict:
    """Measure background 3-axis edge energies (0,B,B) for B=1..7 and forward/reverse triples."""
    T, _, _ = load_complex_or_real_array(path)
    T6 = T.reshape(8, 8, 8, 8, 8, 8).transpose(0, 2, 4, 1, 3, 5)
    B6 = T6[:, :, :, :, [0, 1], :]
    edge = np.sum(B6.real ** 2 + B6.imag ** 2, axis=(3, 4, 5))
    # Reference: mean of complement edges (0, B, B) for B in {4, 5, 6, 7}
    ref_comp = float(np.mean([edge[0, B, B] for B in (4, 5, 6, 7)]))
    e_123 = [float(edge[0, B, B] / ref_comp) for B in (1, 2, 3)]
    e_4567 = [float(edge[0, B, B] / ref_comp) for B in (4, 5, 6, 7)]
    # Forward vs reverse triples for H4: (1,2,3) vs (2,1,3), (2,3,1) vs (3,2,1), (3,1,2) vs (1,3,2)
    # Note: in (A,B,C), B is the middle index where our imag seed sits
    # For B=1: (2,1,3); for B=2: (3,2,1); for B=3: (1,3,2)
    b_asym = {
        "B1_011": round(e_123[0], 6),
        "B2_022": round(e_123[1], 6),
        "B3_033": round(e_123[2], 6),
        "comp_min": round(min(e_4567), 6),
        "comp_max": round(max(e_4567), 6),
        "d_B1": round(1.0 - e_123[0], 6),
        "d_B2": round(1.0 - e_123[1], 6),
        "d_B3": round(1.0 - e_123[2], 6),
    }
    return b_asym


def main():
    os.makedirs(OUT_DIR, exist_ok=True)
    t0 = time.time()
    lines = []

    def log(s: str = ""):
        lines.append(s)
        print(s, flush=True)

    O8 = make_mult_table(8)
    h_unit, m8_unit, active_ac, probe_b = extract_H_and_M8(H_SRC)
    p_h4 = build_hurwitz_probe(4, m8_unit, active_ac, probe_b)

    log("=== Experiment A: Strong-Coupling Limit of 1-Particle Real H4 (512-bit, tau=40 & 100) ===")
    exp_a = {}
    eps_list = [("50/100", 0.50), ("70/100", 0.70), ("90/100", 0.90), ("100/100", 1.00), ("120/100", 1.20), ("150/100", 1.50), ("200/100", 2.00)]
    for estr, ef in eps_list:
        tag = estr.replace("/", "_")
        init_p = os.path.join(OUT_DIR, f"init_expA_{tag}.tri2")
        write_superposed_init(init_p, h_unit, p_h4, estr)
        odir = os.path.join(OUT_DIR, f"expA_{tag}_p512")
        p = subprocess.run([
            ENGINE, "--init-file", init_p, "--prec", "512", "--steps", "100",
            "--threads", "10", "--save-steps", "40,100", "--out-dir", odir
        ], capture_output=True, text=True)
        if p.returncode != 0:
            raise RuntimeError(p.stderr)
        r40 = decompose_state(os.path.join(odir, "states", "state_tau_000040.tri2"), compute_tri_flag=True)
        r100 = decompose_state(os.path.join(odir, "states", "state_tau_000100.tri2"), compute_tri_flag=True)
        exp_a[f"{ef:.2f}"] = {"tau40": r40, "tau100": r100}
        log("eps=%.2f (tau=100) | nz=%3d dom=%3d | t=%.6f R=%.6f Q=%.6f | t+R=%.8f | ||Tri||=%.8f (R^2=%.5f) | 64e: max=%.6f(%d) min=%.6f(%d)" % (
            ef, r100["nz"], r100["dom_nz"], r100["t"], r100["R"], r100["Q"], r100["t_plus_R"],
            r100["norm_Tri_T"], r100["R_sq_from_Tri"],
            r100["bg_64edge_amp_max"], r100["bg_64edge_n_high"], r100["bg_64edge_amp_min"], r100["bg_64edge_n_low"]
        ))
    log("")

    log("=== Experiment B: 3-Axis SO(3) Vector Readout Test (fixed ||alpha||=0.08, 512-bit, tau=40 & 200) ===")
    # Build unit-norm imaginary slices for B=1, B=2, B=3 inside H4 {0,1,2,3}
    p_im_axes = {}
    for B_ax in (1, 2, 3):
        tr = [(A, B_ax, C, O8[A][B_ax][C]) for A in range(4) for C in range(4) if O8[A][B_ax][C] != 0]
        p_im_axes[B_ax] = build_outer_subset_probe(tr, m8_unit, active_ac, probe_b)

    with mpmath.workprec(600):
        eps_re = mpmath.mpf(16) / 100
        a_norm = mpmath.mpf(8) / 100
        init_re = os.path.join(OUT_DIR, "init_expB_base_real.tri2")
        write_real_init(init_re, h_unit, [(p_h4, eps_re)])

        inv_s2 = a_norm / mpmath.sqrt(2)
        inv_s3 = a_norm / mpmath.sqrt(3)
        vec_cases = [
            ("v_100", (a_norm, mpmath.mpf(0), mpmath.mpf(0))),
            ("v_010", (mpmath.mpf(0), a_norm, mpmath.mpf(0))),
            ("v_110", (inv_s2, inv_s2, mpmath.mpf(0))),
            ("v_340", (a_norm * 3 / 5, a_norm * 4 / 5, mpmath.mpf(0))),
            ("v_111", (inv_s3, inv_s3, inv_s3)),
        ]

    exp_b = {}
    for cname, (a1, a2, a3) in vec_cases:
        extras = []
        if a1 != 0: extras.append((p_im_axes[1], a1))
        if a2 != 0: extras.append((p_im_axes[2], a2))
        if a3 != 0: extras.append((p_im_axes[3], a3))
        iargs = build_imag_args(extras)
        odir = os.path.join(OUT_DIR, f"expB_{cname}_p512")
        p = subprocess.run([
            ENGINE, "--init-file", init_re, *iargs,
            "--prec", "512", "--steps", "200", "--threads", "10",
            "--save-steps", "40,200", "--out-dir", odir
        ], capture_output=True, text=True)
        if p.returncode != 0:
            raise RuntimeError(p.stderr)
        p40 = os.path.join(odir, "states", "state_tau_000040.tri2")
        p200 = os.path.join(odir, "states", "state_tau_000200.tri2")
        r40 = decompose_state(p40, compute_tri_flag=True)
        r200 = decompose_state(p200, compute_tri_flag=True)
        prof40 = measure_3axis_bg_profile(p40)
        prof200 = measure_3axis_bg_profile(p200)
        exp_b[cname] = {"tau40": r40, "tau200": r200, "prof40": prof40, "prof200": prof200}
        log("%-6s (tau= 40) | ||Tri||=%.8f | t=%.6f R=%.6f Q=%.6f | d=(%+.5f, %+.5f, %+.5f)" % (
            cname, r40["norm_Tri_T"], r40["t"], r40["R"], r40["Q"], prof40["d_B1"], prof40["d_B2"], prof40["d_B3"]
        ))
        log("%-6s (tau=200) | ||Tri||=%.8f | t=%.6f R=%.6f Q=%.6f | d=(%+.5f, %+.5f, %+.5f)" % (
            cname, r200["norm_Tri_T"], r200["t"], r200["R"], r200["Q"], prof200["d_B1"], prof200["d_B2"], prof200["d_B3"]
        ))

    elapsed = round(time.time() - t0, 3)
    log(f"\nElapsed: {elapsed}s")

    summary = {
        "generated_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "elapsed_sec": elapsed,
        "experiment_A_strong_coupling": exp_a,
        "experiment_B_3axis_SO3": exp_b,
    }
    with open(os.path.join(OUT_DIR, "summary.json"), "w", encoding="utf-8") as f:
        json.dump(summary, f, indent=2, ensure_ascii=False)
    with open(os.path.join(OUT_DIR, "report.txt"), "w", encoding="utf-8") as f:
        f.write("\n".join(lines) + "\n")
    print(f"Saved -> {OUT_DIR}", flush=True)


if __name__ == "__main__":
    main()
