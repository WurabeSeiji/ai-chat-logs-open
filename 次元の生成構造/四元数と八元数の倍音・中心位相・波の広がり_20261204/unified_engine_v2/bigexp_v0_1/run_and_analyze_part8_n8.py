#!/usr/bin/env python3
"""
Stage 3: Part 8 (K=0, N=8, kappa linear mixing & O8*(kappa) stability)
on Unlimited-Exponent Multiprecision Engine (bigexp_v0_1 --kappa).

Tests:
  (3-A) Unseeded O8 under pow2-scaled kappa mixing:
        kappa in {1/5, 1/2, 5/8, 7/10, 76/100, 4/5, 5/6, 9/10}, 400 steps, 256 & 512 bit.
        Measures convergence to fixed point vs oscillation (delta between tau=399 and tau=400).
  (3-B) Seeded O8 (outside-64-cell seed (0,1,0)+1/100000) under same kappa sweep,
        200 steps, 256 & 512 bit -> checks instability across ALL kappa (no 0.763 floor window).
"""

from __future__ import annotations
import json
import os
import subprocess
import sys
import time
import mpmath

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, SCRIPT_DIR)
import tri_bigexp_io as tbio

ENGINE = os.path.join(SCRIPT_DIR, "tri_bigexp_mp_engine")
OUT_BASE = os.path.join(SCRIPT_DIR, "runs", "stage3_part8_n8")

KAPPAS = ["1/5", "1/2", "5/8", "7/10", "76/100", "4/5", "5/6", "9/10"]


def run_engine(args: list[str]) -> tuple[int, str, str]:
    p = subprocess.run([ENGINE] + args, capture_output=True, text=True)
    return p.returncode, p.stdout.strip(), p.stderr.strip()


def state_proj_dist(path_a: str, path_b: str, eval_prec: int = 320) -> str:
    """Compute projective distance sqrt(1 - (u.v/(||u||||v||))^2) in mpmath."""
    sa = tbio.load_bigexp_state_mpmath(path_a, eval_prec)
    sb = tbio.load_bigexp_state_mpmath(path_b, eval_prec)
    ea_map, eb_map = sa["entries"], sb["entries"]
    if not ea_map or not eb_map:
        return "1.0"
    with mpmath.workprec(eval_prec):
        emax_a = max(e for _, e in ea_map.values())
        emax_b = max(e for _, e in eb_map.values())
        guard = eval_prec // 2 + 64
        ua = {k: mpmath.ldexp(m, e - emax_a) for k, (m, e) in ea_map.items() if e - emax_a >= -guard}
        ub = {k: mpmath.ldexp(m, e - emax_b) for k, (m, e) in eb_map.items() if e - emax_b >= -guard}
        na2 = sum(v * v for v in ua.values())
        nb2 = sum(v * v for v in ub.values())
        dot = sum(ua[k] * ub[k] for k in set(ua.keys()) & set(ub.keys()))
        cos2 = (dot * dot) / (na2 * nb2)
        if cos2 >= 1:
            return "0.0"
        return mpmath.nstr(mpmath.sqrt(1 - cos2), 10)


def run_sweep(tag: str, seed_args: list[str], steps: int) -> dict:
    base = os.path.join(OUT_BASE, tag)
    os.makedirs(base, exist_ok=True)
    res = {}
    for kstr in KAPPAS:
        kname = kstr.replace("/", "_")
        res[kstr] = {}
        for prec in (256, 512):
            odir = os.path.join(base, f"k_{kname}_p{prec}")
            snaps = f"0,50,100,{steps-1},{steps}"
            rc, _, err = run_engine([
                "--init", "O8", *seed_args,
                "--kappa", kstr,
                "--prec", str(prec),
                "--steps", str(steps),
                "--threads", "8",
                "--save-steps", snaps,
                "--out-dir", odir,
            ])
            if rc != 0:
                raise RuntimeError(f"{tag} k={kstr} p={prec}: {err}")
            traj = tbio.load_trajectory(os.path.join(odir, "trajectory.tsv"))
            p_prev = os.path.join(odir, "states", f"state_tau_{steps-1:06d}.tri2")
            p_last = os.path.join(odir, "states", f"state_tau_{steps:06d}.tri2")
            p_init = os.path.join(odir, "states", "state_tau_000000.tri2")
            step_dist = state_proj_dist(p_prev, p_last, prec + 64)
            init_dist = state_proj_dist(p_init, p_last, prec + 64)
            res[kstr][f"prec{prec}"] = {
                "nz_final": traj[-1]["nz"],
                "min_e_bitlen_final": traj[-1]["min_e_bitlen"],
                "step_proj_dist_final": step_dist,
                "dist_from_init": init_dist,
                "k_tri_tail4": [r["k_tri"] for r in traj[-4:]],
                "k_mix_tail4": [r["k_mix"] for r in traj[-4:]],
            }
        # Compare 256 vs 512 at final step
        p256 = os.path.join(base, f"k_{kname}_p256", "states", f"state_tau_{steps:06d}.tri2")
        p512 = os.path.join(base, f"k_{kname}_p512", "states", f"state_tau_{steps:06d}.tri2")
        res[kstr]["proj_dist_256_vs_512_final"] = state_proj_dist(p256, p512, 600)
    return res


def main():
    os.makedirs(OUT_BASE, exist_ok=True)
    t0 = time.time()
    print("=== Running (3-A) Unseeded O8 kappa sweep (400 steps) ===")
    r3a = run_sweep("3A_unseeded", [], 400)
    print("=== Running (3-B) Seeded O8 (0,1,0)+1e-5 kappa sweep (200 steps) ===")
    r3b = run_sweep("3B_seeded_010_1e5", ["--seed", "0,1,0,1/100000"], 200)
    full = {
        "total_elapsed_sec": round(time.time() - t0, 3),
        "3A_unseeded_400": r3a,
        "3B_seeded_010_1e5_200": r3b,
    }
    out_json = os.path.join(OUT_BASE, "stage3_summary.json")
    with open(out_json, "w", encoding="utf-8") as f:
        json.dump(full, f, indent=2, ensure_ascii=False)
    print(f"=== Stage 3 Complete in {full['total_elapsed_sec']}s -> {out_json} ===")
    print(json.dumps(full, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
