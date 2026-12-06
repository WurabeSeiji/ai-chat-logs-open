#!/usr/bin/env python3
"""
S3 (H4) Localized Probe with Asymmetric Imaginary Part on Stable Background H (tau=400, 512-bit).
Tests 4 cases (256-bit & 512-bit two-precision, tau=0..200):
  H4-A: Real H4 {0,1,2,3} control (eps=0.16)
  H4-B: Real H4 {0,1,2,3} + internal directional imag along B=1 inside H4 (eps_im=0.08)
  H4-C: Real H4 {0,1,2,3} + shift-out imag along B=4 mapping {0..3} -> {4..7} (eps_im=0.08)
  H4-D: Real H4 {0,1,2,3} + tilted second quaternion H4' {0,1,4,5} as imag (eps_im=0.08)
"""

from __future__ import annotations
import json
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

import tri_bigexp_io as tbio
from bm_product_algebra_tables_v0 import make_mult_table
from run_and_analyze_n64_stage2_3_probes import extract_H_and_M8, build_hurwitz_probe
from run_and_analyze_localized_asym_imag import load_complex_or_real_array

ENGINE = os.path.join(SCRIPT_DIR, "tri_bigexp_mp_engine")
H_SRC = os.path.join(SCRIPT_DIR, "runs", "n64_control_bigexp_500", "I1_prec512", "states", "state_tau_000400.tri2")
OUT_BASE = os.path.join(SCRIPT_DIR, "runs", "h4_asym_imag_v1")


def run_engine(args: list[str]) -> tuple[int, str, str]:
    p = subprocess.run([ENGINE] + args, capture_output=True, text=True)
    return p.returncode, p.stdout.strip(), p.stderr.strip()


def build_outer_subset_probe(triples_with_sign: list[tuple[int, int, int, int]],
                             m8_unit: dict, active_ac: list[int], probe_b: list[int]) -> dict:
    with mpmath.workprec(600):
        raw = {}
        for A, B, C, sgn in triples_with_sign:
            if sgn == 0:
                continue
            for a in active_ac:
                for idx_b, b in enumerate(probe_b):
                    for c in active_ac:
                        raw[(A * 8 + a, B * 8 + b, C * 8 + c)] = mpmath.mpf(sgn) * m8_unit[(a, idx_b, c)]
        nrm = mpmath.sqrt(sum(v * v for v in raw.values()))
        return {k: v / nrm for k, v in raw.items()}


def analyze_h4_snapshot(path: str, probe_b: list[int], u_h4_ref: np.ndarray) -> dict:
    arr, exact_nz, dom_nz = load_complex_or_real_array(path)
    T6 = arr.reshape(8, 8, 8, 8, 8, 8).transpose(0, 2, 4, 1, 3, 5)
    abs2 = (T6.real ** 2) + (T6.imag ** 2)

    bgt = T6[:, :, :, :, [0, 1], :]
    prt = T6[:, :, :, :, probe_b, :]

    # Structure purity (rank-1 SVD)
    s_bg = np.linalg.svd(bgt.reshape(512, -1), compute_uv=False)
    r1_bg = float((s_bg[0] ** 2) / np.sum(s_bg ** 2)) if np.sum(s_bg ** 2) > 0 else 0.0
    u_pr, s_pr, _ = np.linalg.svd(prt.reshape(512, -1), full_matrices=False)
    r1_pr = float((s_pr[0] ** 2) / np.sum(s_pr ** 2)) if np.sum(s_pr ** 2) > 0 else 0.0

    # Overlap of probe outer shape with H4 {0,1,2,3}
    h4_ov = float(abs(np.vdot(u_pr[:, 0], u_h4_ref)))

    # Probe site energies & H4 {0..3} vs complement {4..7}
    pr_abs2 = (prt.real ** 2) + (prt.imag ** 2)
    pr_tot = float(np.sum(pr_abs2))
    pr_sites = [round(float(np.sum(pr_abs2[A])) / pr_tot, 6) if pr_tot > 0 else 0.0 for A in range(8)]
    pr_in_h4_triples = float(np.sum(pr_abs2[:4, :4, :4])) / pr_tot if pr_tot > 0 else 0.0
    pr_in_03_sites = sum(pr_sites[:4])
    pr_imag_frac = float(np.sum(prt.imag ** 2)) / pr_tot if pr_tot > 0 else 0.0

    # Background site energies & directional ratios
    bg_abs2 = (bgt.real ** 2) + (bgt.imag ** 2)
    bg_tot = float(np.sum(bg_abs2))
    bg_sites = [round(float(np.sum(bg_abs2[A])) / bg_tot, 6) if bg_tot > 0 else 0.0 for A in range(8)]
    bg_imag_frac = float(np.sum(bgt.imag ** 2)) / bg_tot if bg_tot > 0 else 0.0
    edge_bg = np.sum(bg_abs2, axis=(3, 4, 5))

    bg_ratios = {
        "bg_011_over_022": round(float(edge_bg[0, 1, 1] / edge_bg[0, 2, 2]), 6) if edge_bg[0, 2, 2] > 0 else 0.0,
        "bg_044_over_022": round(float(edge_bg[0, 4, 4] / edge_bg[0, 2, 2]), 6) if edge_bg[0, 2, 2] > 0 else 0.0,
        "bg_044_over_066": round(float(edge_bg[0, 4, 4] / edge_bg[0, 6, 6]), 6) if edge_bg[0, 6, 6] > 0 else 0.0,
        "bg_h4_over_comp": round(float(np.sum(edge_bg[:4, :4, :4]) / max(np.sum(edge_bg[4:, 4:, :4]), 1e-30)), 6),
    }

    return {
        "exact_nz": exact_nz,
        "dom_nz": dom_nz,
        "r1_bg": round(r1_bg, 6),
        "r1_pr": round(r1_pr, 6),
        "h4_ov": round(h4_ov, 6),
        "probe_total_energy": round(pr_tot, 8),
        "probe_imag_frac": round(pr_imag_frac, 6),
        "pr_in_h4_triples": round(pr_in_h4_triples, 6),
        "pr_in_03_sites": round(pr_in_03_sites, 6),
        "pr_sites": pr_sites,
        "bg_imag_frac": round(bg_imag_frac, 6),
        "bg_sites": bg_sites,
        "bg_ratios": bg_ratios,
    }


def main():
    os.makedirs(OUT_BASE, exist_ok=True)
    t0 = time.time()
    O8 = make_mult_table(8)
    h_unit, m8_unit, active_ac, probe_b = extract_H_and_M8(H_SRC)

    # Reference H4 outer vector (unit-norm 512-dim)
    h4_outer = np.zeros((8, 8, 8), dtype=np.float64)
    for i in range(4):
        for j in range(4):
            for k in range(4):
                h4_outer[i, j, k] = O8[i][j][k]
    u_h4_ref = h4_outer.ravel() / np.linalg.norm(h4_outer)

    # Base real init: H + 0.16 * H4{0,1,2,3}
    eps = mpmath.mpf(16) / 100
    eps_im = mpmath.mpf(8) / 100
    p_h4 = build_hurwitz_probe(4, m8_unit, active_ac, probe_b)
    init_real_path = os.path.join(OUT_BASE, "init_H_plus_H4_real.tri2")
    with mpmath.workprec(600):
        comb = dict(h_unit)
        for k, v in p_h4.items():
            comb[k] = comb.get(k, mpmath.mpf(0)) + eps * v
        str_map = {k: mpmath.nstr(v, 170) for k, v in comb.items() if v != 0}
    tbio.write_bigexp_state_dec(init_real_path, 64, str_map, E=0, tau=0, prec_bits=512)

    # Build the 3 asymmetric imaginary perturbations
    # B: internal B=1 slice inside H4 {0,1,2,3}
    triples_B = [(A, 1, C, O8[A][1][C]) for A in range(4) for C in range(4) if O8[A][1][C] != 0]
    p_im_B = build_outer_subset_probe(triples_B, m8_unit, active_ac, probe_b)

    # C: shift-out B=4 slice mapping A in {0..3} -> C in {4..7}
    triples_C = [(A, 4, C, O8[A][4][C]) for A in range(4) for C in range(4, 8) if O8[A][4][C] != 0]
    p_im_C = build_outer_subset_probe(triples_C, m8_unit, active_ac, probe_b)

    # D: tilted quaternion H4' = {0,1,4,5}
    sub_D = [0, 1, 4, 5]
    triples_D = [(A, B, C, O8[A][B][C]) for A in sub_D for B in sub_D for C in sub_D if O8[A][B][C] != 0]
    p_im_D = build_outer_subset_probe(triples_D, m8_unit, active_ac, probe_b)

    def build_imag_args(probe_dict: dict, scale: mpmath.mpf) -> list[str]:
        args = []
        with mpmath.workprec(600):
            for (i, j, k), v in probe_dict.items():
                args += ["--seed-imag", f"{i},{j},{k},{mpmath.nstr(scale * v, 170)}"]
        return args

    cases = [
        ("H4_A_ctrl_real", []),
        ("H4_B_internal_e1_imag", build_imag_args(p_im_B, eps_im)),
        ("H4_C_shift_e4_imag", build_imag_args(p_im_C, eps_im)),
        ("H4_D_tilted_H4p_imag", build_imag_args(p_im_D, eps_im)),
    ]

    save_steps = [0, 1, 2, 5, 10, 20, 40, 60, 100, 200]
    save_str = ",".join(str(s) for s in save_steps)
    summary = {"save_steps": save_steps, "cases": {}}

    for cname, imag_args in cases:
        print(f"\n=== Running {cname} ===", flush=True)
        cres = {}
        for prec in (256, 512):
            odir = os.path.join(OUT_BASE, f"{cname}_p{prec}")
            rc, _, err = run_engine([
                "--init-file", init_real_path, *imag_args,
                "--prec", str(prec), "--steps", "200", "--threads", "10",
                "--save-steps", save_str, "--out-dir", odir,
            ])
            if rc != 0:
                raise RuntimeError(f"{cname} p{prec} failed: {err}")
            snaps = {}
            for s in save_steps:
                sp = os.path.join(odir, "states", f"state_tau_{s:06d}.tri2")
                snaps[str(s)] = analyze_h4_snapshot(sp, probe_b, u_h4_ref)
            cres[f"prec{prec}"] = snaps
        # Check tau=40 raw diff between 256 and 512
        a256, _, _ = load_complex_or_real_array(os.path.join(OUT_BASE, f"{cname}_p256", "states", "state_tau_000040.tri2"))
        a512, _, _ = load_complex_or_real_array(os.path.join(OUT_BASE, f"{cname}_p512", "states", "state_tau_000040.tri2"))
        cres["tau40_raw_diff_256_vs_512"] = float(np.linalg.norm(a256 - a512))
        summary["cases"][cname] = cres
        # Print 512-bit trajectory
        for s in save_steps:
            r = cres["prec512"][str(s)]
            print("  tau=%3d nz=%4d r1_pr=%.4f h4_ov=%.4f E_pr=%.5f pr_im=%.4f inH4=%.4f 03s=%.4f bg_r=%s" % (
                s, r["exact_nz"], r["r1_pr"], r["h4_ov"], r["probe_total_energy"], r["probe_imag_frac"],
                r["pr_in_h4_triples"], r["pr_in_03_sites"], r["bg_ratios"]
            ), flush=True)

    summary["elapsed_sec"] = round(time.time() - t0, 3)
    out_json = os.path.join(OUT_BASE, "summary.json")
    with open(out_json, "w", encoding="utf-8") as f:
        json.dump(summary, f, indent=2, ensure_ascii=False)
    print(f"\nDone in {summary['elapsed_sec']}s -> {out_json}", flush=True)


if __name__ == "__main__":
    main()
