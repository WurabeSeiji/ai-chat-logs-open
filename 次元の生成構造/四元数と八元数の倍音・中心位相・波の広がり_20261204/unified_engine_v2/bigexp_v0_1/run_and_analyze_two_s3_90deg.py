#!/usr/bin/env python3
"""
Two S3 (H4) Particles with 90-degree Phase Difference on Stable Background H (tau=400, 512-bit).
Tests 3 cases (256 & 512 bit, tau=0..500):
  2P_1_sep_diffH4 : Particle 1 in ch {4,5} as real H4{0,1,2,3} (0 deg),
                    Particle 2 in ch {6,7} as imag H4'{0,1,4,5} (90 deg), both eps=0.16
  2P_2_sep_sameH4 : Particle 1 in ch {4,5} as real H4{0,1,2,3} (0 deg),
                    Particle 2 in ch {6,7} as imag H4{0,1,2,3} (90 deg), both eps=0.16
  2P_3_samech_diff: Particle 1 & 2 both in ch {4,5}: real H4{0,1,2,3} + imag H4'{0,1,4,5}, eps=0.16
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
from run_and_analyze_n64_stage2_3_probes import extract_H_and_M8
from run_and_analyze_h4_asym_imag import build_outer_subset_probe
from run_and_analyze_h4b_plus_even import write_real_init, build_imag_args
from run_and_analyze_localized_asym_imag import load_complex_or_real_array

ENGINE = os.path.join(SCRIPT_DIR, "tri_bigexp_mp_engine")
H_SRC = os.path.join(SCRIPT_DIR, "runs", "n64_control_bigexp_500", "I1_prec512", "states", "state_tau_000400.tri2")
OUT_BASE = os.path.join(SCRIPT_DIR, "runs", "two_s3_90deg_v1")


def phase_angle_deg(z: complex) -> float:
    return math.degrees(math.atan2(z.imag, z.real))


def analyze_two_particles(path: str, u_h4: np.ndarray, u_h4p: np.ndarray,
                          ch1: list[int], ch2: list[int], same_ch: bool) -> dict:
    arr, nz, dom = load_complex_or_real_array(path)
    T6 = arr.reshape(8, 8, 8, 8, 8, 8).transpose(0, 2, 4, 1, 3, 5)
    bgt = T6[:, :, :, :, [0, 1], :]
    p1t = T6[:, :, :, :, ch1, :]
    p2t = T6[:, :, :, :, ch2, :]
    ch23_e = float(np.sum(T6[:, :, :, :, [2, 3], :].real ** 2 + T6[:, :, :, :, [2, 3], :].imag ** 2))

    bg_e = float(np.sum(bgt.real ** 2 + bgt.imag ** 2))
    p1_e = float(np.sum(p1t.real ** 2 + p1t.imag ** 2))
    p2_e = float(np.sum(p2t.real ** 2 + p2t.imag ** 2))

    # SVD purity & overlap with H4 / H4'
    u1, s1, v1 = np.linalg.svd(p1t.reshape(512, -1), full_matrices=False)
    r1_p1 = float((s1[0] ** 2) / np.sum(s1 ** 2)) if np.sum(s1 ** 2) > 0 else 0.0
    ov1_h4 = float(abs(np.vdot(u1[:, 0], u_h4)))

    u2, s2, v2 = np.linalg.svd(p2t.reshape(512, -1), full_matrices=False)
    r1_p2 = float((s2[0] ** 2) / np.sum(s2 ** 2)) if np.sum(s2 ** 2) > 0 else 0.0
    ov2_h4 = float(abs(np.vdot(u2[:, 0], u_h4)))
    ov2_h4p = float(abs(np.vdot(u2[:, 0], u_h4p)))

    # Relative phase between Particle 1 and Particle 2:
    # Measure complex projection onto H4 (in ch1) and onto target H4/H4' (in ch2) using same inner fiber reference
    # Inner fiber reference from background b=0,1 at (0,0,0)
    # Better: directly take complex inner product between (0,0,0) fiber of p1 and p2!
    # At outer (0,0,0), both H4 and H4' have +1!
    f_bg = bgt[0, 0, 0, :, :, :]  # (8,2,8)
    f_p1 = p1t[0, 0, 0, :, :, :]
    f_p2 = p2t[0, 0, 0, :, :, :]
    # Complex amplitude of p1 vs bg and p2 vs bg at (0,0,0)
    z1_bg = complex(np.vdot(f_bg, f_p1))
    z2_bg = complex(np.vdot(f_bg, f_p2))
    # Relative phase between p2 and p1 at (0,0,0)
    z_rel = complex(np.vdot(f_p1, f_p2))
    rel_deg = phase_angle_deg(z_rel) if abs(z_rel) > 1e-15 else 0.0
    p1_deg = phase_angle_deg(z1_bg) if abs(z1_bg) > 1e-15 else 0.0
    p2_deg = phase_angle_deg(z2_bg) if abs(z2_bg) > 1e-15 else 0.0

    # Also for same_ch, check phase difference between H4-only edge (0,2,2) and H4'-only edge (0,4,4)
    z_edge2 = complex(np.vdot(f_bg, p1t[0, 2, 2, :, :, :]))
    z_edge4 = complex(np.vdot(f_bg, p1t[0, 4, 4, :, :, :]))
    samech_rel_deg = phase_angle_deg(z_edge4 * np.conj(z_edge2)) if (abs(z_edge2) > 1e-15 and abs(z_edge4) > 1e-15) else 0.0

    # Background viewing-angle ratios
    edge_bg = np.sum(bgt.real ** 2 + bgt.imag ** 2, axis=(3, 4, 5))
    bg_ratios = {
        "bg_011_over_066": round(float(edge_bg[0, 1, 1] / edge_bg[0, 6, 6]), 6) if edge_bg[0, 6, 6] > 0 else 0.0,
        "bg_022_over_066": round(float(edge_bg[0, 2, 2] / edge_bg[0, 6, 6]), 6) if edge_bg[0, 6, 6] > 0 else 0.0,
        "bg_044_over_066": round(float(edge_bg[0, 4, 4] / edge_bg[0, 6, 6]), 6) if edge_bg[0, 6, 6] > 0 else 0.0,
    }

    return {
        "exact_nz": nz,
        "dom_nz": dom,
        "E_bg": round(bg_e, 6),
        "E_p1": round(p1_e, 6),
        "E_p2": round(p2_e, 6),
        "E_ch23_leak": round(ch23_e, 8),
        "r1_p1": round(r1_p1, 6),
        "r1_p2": round(r1_p2, 6),
        "ov1_h4": round(ov1_h4, 6),
        "ov2_h4": round(ov2_h4, 6),
        "ov2_h4p": round(ov2_h4p, 6),
        "p1_vs_bg_deg": round(p1_deg, 3),
        "p2_vs_bg_deg": round(p2_deg, 3),
        "rel_p2_minus_p1_deg": round(rel_deg, 3),
        "samech_edge4_minus_edge2_deg": round(samech_rel_deg, 3),
        "bg_ratios": bg_ratios,
    }


def main():
    os.makedirs(OUT_BASE, exist_ok=True)
    t0 = time.time()
    O8 = make_mult_table(8)
    h_unit, m8_unit, active_ac, _ = extract_H_and_M8(H_SRC)
    ch1 = [4, 5]
    ch2 = [6, 7]

    # Reference outer unit vectors for H4 {0,1,2,3} and H4' {0,1,4,5}
    h4_arr = np.zeros((8, 8, 8))
    h4p_arr = np.zeros((8, 8, 8))
    for i in range(4):
        for j in range(4):
            for k in range(4):
                h4_arr[i, j, k] = O8[i][j][k]
    sub_p = [0, 1, 4, 5]
    for i in sub_p:
        for j in sub_p:
            for k in sub_p:
                h4p_arr[i, j, k] = O8[i][j][k]
    u_h4 = h4_arr.ravel() / np.linalg.norm(h4_arr)
    u_h4p = h4p_arr.ravel() / np.linalg.norm(h4p_arr)

    triples_h4 = [(A, B, C, O8[A][B][C]) for A in range(4) for B in range(4) for C in range(4) if O8[A][B][C] != 0]
    triples_h4p = [(A, B, C, O8[A][B][C]) for A in sub_p for B in sub_p for C in sub_p if O8[A][B][C] != 0]

    p1_h4_ch1 = build_outer_subset_probe(triples_h4, m8_unit, active_ac, ch1)
    p2_h4_ch2 = build_outer_subset_probe(triples_h4, m8_unit, active_ac, ch2)
    p2_h4p_ch2 = build_outer_subset_probe(triples_h4p, m8_unit, active_ac, ch2)
    p2_h4p_ch1 = build_outer_subset_probe(triples_h4p, m8_unit, active_ac, ch1)

    eps = mpmath.mpf(16) / 100

    cases = [
        ("2P_1_sep_diffH4", [(p1_h4_ch1, eps)], [(p2_h4p_ch2, eps)], False),
        ("2P_2_sep_sameH4", [(p1_h4_ch1, eps)], [(p2_h4_ch2, eps)], False),
        ("2P_3_samech_diff", [(p1_h4_ch1, eps)], [(p2_h4p_ch1, eps)], True),
    ]

    save_steps = [0, 1, 2, 10, 40, 100, 200, 340, 500]
    save_str = ",".join(str(s) for s in save_steps)
    summary = {"save_steps": save_steps, "cases": {}}

    for cname, r_ex, i_ex, same_ch in cases:
        init_p = os.path.join(OUT_BASE, f"init_{cname}.tri2")
        write_real_init(init_p, h_unit, r_ex)
        iargs = build_imag_args(i_ex)
        cres = {}
        for prec in (256, 512):
            odir = os.path.join(OUT_BASE, f"{cname}_p{prec}")
            p = subprocess.run([
                ENGINE, "--init-file", init_p, *iargs,
                "--prec", str(prec), "--steps", "500", "--threads", "10",
                "--save-steps", save_str, "--out-dir", odir
            ], capture_output=True, text=True)
            if p.returncode != 0:
                raise RuntimeError(f"{cname} p{prec} failed: {p.stderr}")
            snaps = {}
            for s in save_steps:
                sp = os.path.join(odir, "states", f"state_tau_{s:06d}.tri2")
                snaps[str(s)] = analyze_two_particles(sp, u_h4, u_h4p, ch1, ch2, same_ch)
            cres[f"prec{prec}"] = snaps
        summary["cases"][cname] = cres
        print(f"\n=== {cname} (512-bit) ===", flush=True)
        for s in save_steps:
            r5 = cres["prec512"][str(s)]
            r2 = cres["prec256"][str(s)]
            d256 = abs(r5["E_p1"] - r2["E_p1"]) + abs(r5["E_p2"] - r2["E_p2"])
            if not same_ch:
                print("  tau=%3d nz=%4d | E1=%.5f E2=%.5f | r1=%.4f/%.4f | ov1=%.4f ov2=%.4f | rel_deg=%+7.2f | bg=%s (d256=%.1e)" % (
                    s, r5["exact_nz"], r5["E_p1"], r5["E_p2"], r5["r1_p1"], r5["r1_p2"],
                    r5["ov1_h4"], r5["ov2_h4p"] if "diff" in cname else r5["ov2_h4"],
                    r5["rel_p2_minus_p1_deg"], r5["bg_ratios"], d256
                ), flush=True)
            else:
                print("  tau=%3d nz=%4d | E_tot=%.5f | r1=%.4f | ov_h4=%.4f ov_h4p=%.4f | edge4-2_deg=%+7.2f | bg=%s (d256=%.1e)" % (
                    s, r5["exact_nz"], r5["E_p1"], r5["r1_p1"], r5["ov1_h4"], r5["ov2_h4p"],
                    r5["samech_edge4_minus_edge2_deg"], r5["bg_ratios"], d256
                ), flush=True)

    summary["elapsed_sec"] = round(time.time() - t0, 3)
    out_json = os.path.join(OUT_BASE, "summary.json")
    with open(out_json, "w", encoding="utf-8") as f:
        json.dump(summary, f, indent=2, ensure_ascii=False)
    print(f"\nDone in {summary['elapsed_sec']}s -> {out_json}", flush=True)


if __name__ == "__main__":
    main()
