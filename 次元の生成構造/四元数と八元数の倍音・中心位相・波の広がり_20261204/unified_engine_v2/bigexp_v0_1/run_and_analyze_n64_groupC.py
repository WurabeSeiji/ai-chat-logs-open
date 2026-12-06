#!/usr/bin/env python3
"""
N64 Group C: Case 2 / Rapid K re-verification on Unified BigExp Engine (bigexp_v0_1, 256 & 512 bit).
Tests:
  (C1) Natural Case 2 continuation: extract the 8 dominant inner channels (a,c in active_ac, b in {0,1})
       from H_tau400 (n64_control_bigexp_500/I1_prec512), preserving its genuine non-product component
       (sigma_2 = 2.576e-7, NO float64 SVD rounding), and evolve for 1,000 steps at 256 & 512 bit.
  (C2) Explicit rational non-product seed on H_pure: add +1/10000 at a single non-product cell inside
       the 8 dominant inner channels, and evolve for 1,000 steps at 256 & 512 bit.
Measures at tau in {0, 100, 200, 500, 1000}:
  - exact_nz, dom_nz, eff_tri_norm
  - Outer 3-axis Gram G_out quaternion frame: x^2/im, |e_3 . v_3|^2, t^2, W^2, top-3 evals
  - Inner Pauli decomposition energy E_rot_in, E_aniso_in
  - 256 bit vs 512 bit comparison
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
from tri_loop_D1_case2_thawed_relational_axes_v0 import build_frame_from_sym8
from run_and_analyze_n64_stage2_3_probes import extract_H_and_M8
from run_and_analyze_n64_groupA import load_dense_f64_from_tri2

ENGINE = os.path.join(SCRIPT_DIR, "tri_bigexp_mp_engine")
H_SRC = os.path.join(SCRIPT_DIR, "runs", "n64_control_bigexp_500", "I1_prec512", "states", "state_tau_000400.tri2")
OUT_BASE = os.path.join(SCRIPT_DIR, "runs", "n64_groupC")


def run_engine(args: list[str]) -> tuple[int, str, str]:
    p = subprocess.run([ENGINE] + args, capture_output=True, text=True)
    return p.returncode, p.stdout.strip(), p.stderr.strip()


def analyze_d1_snapshot(snap_path: str, active_ac: list[int], O8: np.ndarray) -> dict:
    U, exact_nz = load_dense_f64_from_tri2(snap_path)
    st = tbio.load_bigexp_state_mpmath(snap_path, 320)
    emax = max(e for _, e in st["entries"].values())
    dom_nz = sum(1 for _, e in st["entries"].values() if e >= emax - 20)

    U6 = U.reshape(8, 8, 8, 8, 8, 8)  # (A, a, C, b, B, c)
    Gi = np.einsum("AacCbB,PacCbB->AP", U6, U6)
    Gj = np.einsum("AaCbBc,AaPbBc->CP", U6, U6)
    Gk = np.einsum("AaCbBc,AaCbPc->BP", U6, U6)
    G_out = 0.5 * ((Gi + Gj + Gk) / 3.0 + ((Gi + Gj + Gk) / 3.0).T)

    a0, a1 = active_ac[0], active_ac[1]
    E_rot_in = 0.0
    E_aniso_in = 0.0
    for b in (0, 1):
        m00 = U6[:, a0, :, b, :, a0]
        m01 = U6[:, a0, :, b, :, a1]
        m10 = U6[:, a1, :, b, :, a0]
        m11 = U6[:, a1, :, b, :, a1]
        z_rot = 0.5 * (m00 + m11) + 1j * 0.5 * (m10 - m01)
        z_aniso = 0.5 * (m00 - m11) + 1j * 0.5 * (m01 + m10)
        E_rot_in += float(2.0 * np.sum(np.abs(z_rot) ** 2))
        E_aniso_in += float(2.0 * np.sum(np.abs(z_aniso) ** 2))

    fr = build_frame_from_sym8(O8, G_out)
    return {
        "exact_nz": exact_nz,
        "dom_nz": dom_nz,
        "x2_over_im": round(float(fr["x2_over_im"]), 8),
        "e3_v3_align": round(float(fr["e3_v3_align"]), 8),
        "t2_frac": round(float(fr["t2_frac"]), 8),
        "W2_frac": round(float(fr["W2_frac"]), 8),
        "E_rot_in": round(E_rot_in, 10),
        "E_aniso_in": round(E_aniso_in, 12),
        "top3_evals": [round(float(x), 8) for x in fr["evals"][:3]],
    }


def main():
    os.makedirs(OUT_BASE, exist_ok=True)
    t0 = time.time()
    O8 = np.array(make_mult_table(8), dtype=np.float64)

    # Extract active_ac and H_pure from H_tau400
    h_pure, m8_unit, active_ac, probe_b = extract_H_and_M8(H_SRC)
    a0, a1 = active_ac[0], active_ac[1]
    print(f"active_ac={active_ac}, probe_b={probe_b}", flush=True)

    # ------------------------------------------------------------------
    # Build C1 init: all entries of H_tau400 in dominant 8 inner channels (a,c in active_ac, b in {0,1})
    # ------------------------------------------------------------------
    st_h = tbio.load_bigexp_state_mpmath(H_SRC, 600)
    emax_h = max(e for _, e in st_h["entries"].values())
    c1_map = {}
    with mpmath.workprec(600):
        raw_c1 = {}
        for (i, j, k), (m, e) in st_h["entries"].items():
            a, b, c = i % 8, j % 8, k % 8
            if a in active_ac and c in active_ac and b in (0, 1):
                raw_c1[(i, j, k)] = mpmath.ldexp(m, e - emax_h)
        nrm_c1 = mpmath.sqrt(sum(v * v for v in raw_c1.values()))
        for key, v in raw_c1.items():
            c1_map[key] = mpmath.nstr(v / nrm_c1, 170)

    init_c1 = os.path.join(OUT_BASE, "init_C1_natural_case2.tri2")
    tbio.write_bigexp_state_dec(init_c1, 64, c1_map, E=0, tau=0, prec_bits=512)
    print(f"C1 init nz={len(c1_map)}", flush=True)

    # ------------------------------------------------------------------
    # Build C2 init: H_pure + 1/10000 at a single non-product cell (0*8+a0, 1*8+0, 2*8+a1)
    # ------------------------------------------------------------------
    c2_map = {}
    with mpmath.workprec(600):
        raw_c2 = dict(h_pure)
        seed_key = (0 * 8 + a0, 1 * 8 + 0, 2 * 8 + a1)
        raw_c2[seed_key] = raw_c2.get(seed_key, mpmath.mpf(0)) + mpmath.mpf(1) / 10000
        nrm_c2 = mpmath.sqrt(sum(v * v for v in raw_c2.values()))
        for key, v in raw_c2.items():
            if v != 0:
                c2_map[key] = mpmath.nstr(v / nrm_c2, 170)

    init_c2 = os.path.join(OUT_BASE, "init_C2_explicit_seed.tri2")
    tbio.write_bigexp_state_dec(init_c2, 64, c2_map, E=0, tau=0, prec_bits=512)
    print(f"C2 init nz={len(c2_map)}", flush=True)

    summary = {"active_ac": active_ac, "C1_init_nz": len(c1_map), "C2_init_nz": len(c2_map)}
    save_steps = [0, 100, 200, 500, 1000]
    save_str = ",".join(str(s) for s in save_steps)

    for tag, init_path in [("C1_natural_case2", init_c1), ("C2_explicit_seed", init_c2)]:
        print(f"=== Running {tag} (1000 steps, 256 & 512 bit) ===", flush=True)
        res_tag = {}
        for prec in (256, 512):
            odir = os.path.join(OUT_BASE, f"{tag}_p{prec}")
            rc, out, err = run_engine([
                "--init-file", init_path, "--prec", str(prec), "--steps", "1000",
                "--threads", "10", "--save-steps", save_str, "--out-dir", odir
            ])
            print(f"  {tag} p={prec}: {out}", flush=True)
            if rc != 0:
                raise RuntimeError(err)
            traj = tbio.load_trajectory(os.path.join(odir, "trajectory.tsv"))
            snaps = {}
            for s in save_steps:
                snap_p = os.path.join(odir, "states", f"state_tau_{s:06d}.tri2")
                d1 = analyze_d1_snapshot(snap_p, active_ac, O8)
                if s > 0:
                    eff = 2.0 ** (traj[s]["k_tri"] + traj[s]["norm_log2"] - 3.0 * traj[s - 1]["norm_log2"])
                    d1["eff_tri_norm"] = round(eff, 8)
                snaps[f"tau{s}"] = d1
            res_tag[f"prec{prec}"] = snaps
        summary[tag] = res_tag

    summary["total_elapsed_sec"] = round(time.time() - t0, 3)
    out_json = os.path.join(OUT_BASE, "n64_groupC_summary.json")
    with open(out_json, "w", encoding="utf-8") as f:
        json.dump(summary, f, indent=2, ensure_ascii=False)
    print(f"=== Group C Complete in {summary['total_elapsed_sec']}s -> {out_json} ===")
    print(json.dumps(summary, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
