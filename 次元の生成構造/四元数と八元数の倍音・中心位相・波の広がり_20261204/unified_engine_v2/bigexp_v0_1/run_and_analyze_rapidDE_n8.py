#!/usr/bin/env python3
"""
Stages 4 & 5: Rapid D & Rapid E (N=8) on Unlimited-Exponent Engine (bigexp_v0_1).

Stage 4 (Rapid D):
  (4-A) G2 3-form phi_8 exact crystal check (100 steps, 256 & 512 bit)
  (4-B) su(3) + deterministic perturbation under kappa in {1/4, 1/2, 4/5}, 400 steps:
        with --antisym (Lambda^3) vs without --antisym (full 512D), 256 & 512 bit
  (4-C) phi_8 + (1/10)*(O8 - phi_8), 3200 steps, 256 & 512 bit

Stage 5 (Rapid E):
  (5-A) phi_8 + (1/10)*(O8 - phi_8), 100,000 steps, 256 & 512 bit:
        verifies tau^(-1/2) convergence and d(tau)*sqrt(tau) -> 0.2025
  (5-B) G2-breaking perturbations eta in {1e-6, 1e-10, 1e-14} (4000 steps, 256 & 512 bit):
        - single-cell e_(1,2,4)
        - general deterministic cos perturbation
"""

from __future__ import annotations
from fractions import Fraction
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

import tri_bigexp_io as tbio
from bm_product_algebra_tables_v0 import make_mult_table

ENGINE = os.path.join(SCRIPT_DIR, "tri_bigexp_mp_engine")
OUT_BASE = os.path.join(SCRIPT_DIR, "runs", "stage4_5_rapidDE_n8")


def run_engine(args: list[str]) -> tuple[int, str, str]:
    p = subprocess.run([ENGINE] + args, capture_output=True, text=True)
    return p.returncode, p.stdout.strip(), p.stderr.strip()


def make_o8_and_phi8():
    O8 = make_mult_table(8)
    o8_map = {}
    phi8_map = {}
    for i in range(8):
        for j in range(8):
            for k in range(8):
                v = O8[i][j][k]
                if v != 0:
                    o8_map[(i, j, k)] = Fraction(v, 1)
                    if i > 0 and j > 0 and k > 0 and len({i, j, k}) == 3:
                        phi8_map[(i, j, k)] = Fraction(v, 1)
    return o8_map, phi8_map


def make_su3_struct_map():
    """Standard Gell-Mann su(3) structure constants f_{abc} (normalized to integers * 1/2 or sqrt(3)/2)."""
    # Exact Gell-Mann f_{abc} (1-based -> 0-based):
    # f_123 = 1, f_147 = 1/2, f_156 = -1/2, f_246 = 1/2, f_257 = 1/2,
    # f_345 = 1/2, f_367 = -1/2, f_458 = sqrt(3)/2, f_678 = sqrt(3)/2
    with mpmath.workprec(600):
        h = mpmath.mpf(1) / 2
        s3 = mpmath.sqrt(3) / 2
        triples = [
            (0, 1, 2, mpmath.mpf(1)),
            (0, 3, 6, h),
            (0, 4, 5, -h),
            (1, 3, 5, h),
            (1, 4, 6, h),
            (2, 3, 4, h),
            (2, 5, 6, -h),
            (3, 4, 7, s3),
            (5, 6, 7, s3),
        ]
        fmap = {}
        perms = [
            ((0, 1, 2), 1), ((1, 2, 0), 1), ((2, 0, 1), 1),
            ((0, 2, 1), -1), ((1, 0, 2), -1), ((2, 1, 0), -1),
        ]
        for a, b, c, val in triples:
            idx = (a, b, c)
            for p, sg in perms:
                key = (idx[p[0]], idx[p[1]], idx[p[2]])
                fmap[key] = mpmath.nstr(val * sg, 170)
    return fmap


def proj_dist_to_o8_orbit(snap_path: str, o8_map: dict, eval_prec: int = 320) -> tuple[float, float]:
    """
    Returns (min(proj_dist(M, O8), proj_dist(M, Tri(O8))), e0_energy_frac).
    Since Tri(O8) has exact entries +-6 on the same 64 cells, we compute both distances directly.
    """
    st = tbio.load_bigexp_state_mpmath(snap_path, eval_prec)
    entries = st["entries"]
    with mpmath.workprec(eval_prec):
        emax = max(e for _, e in entries.values())
        guard = eval_prec // 2 + 64
        u = {k: mpmath.ldexp(m, e - emax) for k, (m, e) in entries.items() if e - emax >= -guard}
        nu2 = sum(v * v for v in u.values())

        # e0 energy fraction (i==0 or j==0 or k==0)
        e0_sq = sum(v * v for (i, j, k), v in u.items() if i == 0 or j == 0 or k == 0)
        e0_frac = float(e0_sq / nu2) if nu2 > 0 else 0.0

        # Reference 1: O8
        def to_mpf(v):
            return mpmath.mpf(v.numerator) / mpmath.mpf(v.denominator) if isinstance(v, Fraction) else mpmath.mpf(v)

        def dist_to_ref(ref_dict):
            nr2 = sum(to_mpf(v) * to_mpf(v) for v in ref_dict.values())
            dot = sum(u[k] * to_mpf(v) for k, v in ref_dict.items() if k in u)
            cos2 = (dot * dot) / (nu2 * nr2)
            if cos2 >= 1:
                return 0.0
            return float(mpmath.sqrt(1 - cos2))

        d_o8 = dist_to_ref(o8_map)
        # Reference 2: Tri(O8): exact integer on 64 cells
        # For O8, Tri(O8)[i,j,k] = +6 if (i==0 or j==0 or k==0)? Let's compute exact Tri(O8) once via signs:
        # Actually easier: compute exact Tri(O8) directly
        O8_arr = make_mult_table(8)
        t1 = np.einsum("ipq,qjr,rpk->ijk", np.array(O8_arr), np.array(O8_arr), np.array(O8_arr))
        tri_o8_map = {(i, j, k): int(t1[i, j, k]) for i in range(8) for j in range(8) for k in range(8) if t1[i, j, k] != 0}
        d_to8 = dist_to_ref(tri_o8_map)
        return min(d_o8, d_to8), e0_frac


def tensor_unfolding_ranks(snap_path: str, eval_prec: int = 256) -> tuple[list[int], float]:
    """Compute effective float64 matrix ranks (tol=1e-6 relative to top singular value) & antisym ratio."""
    st = tbio.load_bigexp_state_mpmath(snap_path, eval_prec)
    entries = st["entries"]
    emax = max(e for _, e in entries.values())
    arr = np.zeros((8, 8, 8), dtype=np.float64)
    for (i, j, k), (m, e) in entries.items():
        if e - emax >= -500:
            arr[i, j, k] = float(mpmath.ldexp(m, e - emax))
    ranks = []
    for mode in range(3):
        mat = np.moveaxis(arr, mode, 0).reshape(8, 64)
        s = np.linalg.svd(mat, compute_uv=False)
        ranks.append(int(np.sum(s > 1e-6 * s[0])) if s[0] > 0 else 0)
    # Antisymmetric energy fraction
    anti = (arr + np.transpose(arr, (1, 2, 0)) + np.transpose(arr, (2, 0, 1))
            - np.transpose(arr, (0, 2, 1)) - np.transpose(arr, (1, 0, 2)) - np.transpose(arr, (2, 1, 0))) / 6.0
    anti_frac = float(np.sum(anti * anti) / np.sum(arr * arr)) if np.sum(arr * arr) > 0 else 0.0
    return ranks, anti_frac


def main():
    os.makedirs(OUT_BASE, exist_ok=True)
    t_all = time.time()
    o8_map, phi8_map = make_o8_and_phi8()
    results = {}

    # ------------------------------------------------------------------
    # (4-A) G2 3-form phi_8 exact crystal check
    # ------------------------------------------------------------------
    print("=== (4-A) G2 3-form phi_8 crystal check ===")
    d4a = os.path.join(OUT_BASE, "4A_phi8_crystal")
    os.makedirs(d4a, exist_ok=True)
    phi_init = os.path.join(d4a, "init_phi8.tri2")
    tbio.write_bigexp_state_dec(phi_init, 8, phi8_map, E=0, tau=0, prec_bits=256)
    r4a = {}
    for prec in (256, 512):
        odir = os.path.join(d4a, f"prec{prec}")
        rc, _, err = run_engine([
            "--init-file", phi_init, "--prec", str(prec), "--steps", "100",
            "--threads", "8", "--save-steps", "0,1,10,100", "--out-dir", odir
        ])
        if rc != 0:
            raise RuntimeError(err)
        traj = tbio.load_trajectory(os.path.join(odir, "trajectory.tsv"))
        r4a[f"prec{prec}"] = {
            "nz_final": traj[-1]["nz"],
            "k_tri_first5": [r["k_tri"] for r in traj[1:6]],
            "norm_log2_tau0": traj[0]["norm_log2"],
            "norm_log2_tau1": traj[1]["norm_log2"],
        }
    r4a["two_prec"] = tbio.compare_runs(os.path.join(d4a, "prec256"), os.path.join(d4a, "prec512"), 600)
    results["4A_phi8_crystal"] = r4a

    # ------------------------------------------------------------------
    # (4-B) su(3) + det pert under kappa in {1/4, 1/2, 4/5}, antisym on vs off
    # ------------------------------------------------------------------
    print("=== (4-B) su(3) kappa mixing: --antisym ON vs OFF ===")
    d4b = os.path.join(OUT_BASE, "4B_su3_kappa")
    os.makedirs(d4b, exist_ok=True)
    su3_map = make_su3_struct_map()
    # Add deterministic antisymmetric perturbation 1e-3 * cos(1+i+3j+7k)
    pert_map = dict(su3_map)
    with mpmath.workprec(600):
        eps = mpmath.mpf(1) / 1000
        for i in range(8):
            for j in range(i + 1, 8):
                for k in range(j + 1, 8):
                    dv = eps * mpmath.cos(1 + i + 3 * j + 7 * k)
                    for (a, b, c), sg in [
                        ((i, j, k), 1), ((j, k, i), 1), ((k, i, j), 1),
                        ((i, k, j), -1), ((j, i, k), -1), ((k, j, i), -1),
                    ]:
                        cur = mpmath.mpf(pert_map.get((a, b, c), "0"))
                        pert_map[(a, b, c)] = mpmath.nstr(cur + dv * sg, 170)
    su3_init = os.path.join(d4b, "init_su3_pert.tri2")
    tbio.write_bigexp_state_dec(su3_init, 8, pert_map, E=0, tau=0, prec_bits=256)

    r4b = {}
    for mode, extra in [("antisym_ON", ["--antisym"]), ("antisym_OFF", [])]:
        r4b[mode] = {}
        for kstr in ["1/4", "1/2", "4/5"]:
            kname = kstr.replace("/", "_")
            r4b[mode][kstr] = {}
            for prec in (256, 512):
                odir = os.path.join(d4b, f"{mode}_k{kname}_p{prec}")
                rc, _, err = run_engine([
                    "--init-file", su3_init, "--kappa", kstr, *extra,
                    "--prec", str(prec), "--steps", "400", "--threads", "8",
                    "--save-steps", "0,100,400", "--out-dir", odir
                ])
                if rc != 0:
                    raise RuntimeError(err)
                sp400 = os.path.join(odir, "states", "state_tau_000400.tri2")
                ranks, anti_frac = tensor_unfolding_ranks(sp400)
                traj = tbio.load_trajectory(os.path.join(odir, "trajectory.tsv"))
                r4b[mode][kstr][f"prec{prec}"] = {
                    "nz_400": traj[-1]["nz"],
                    "unfolding_ranks_400": ranks,
                    "antisym_energy_frac_400": round(anti_frac, 8),
                }
            r4b[mode][kstr]["two_prec_400"] = tbio.compare_runs(
                os.path.join(d4b, f"{mode}_k{kname}_p256"),
                os.path.join(d4b, f"{mode}_k{kname}_p512"),
                600,
            )["snapshots"][-1]
    results["4B_su3_kappa"] = r4b

    # ------------------------------------------------------------------
    # (4-C & 5-A) phi_8 + (1/10)*(O8 - phi_8), 100,000 steps (covers 3,200 & 100,000)
    # ------------------------------------------------------------------
    print("=== (4-C & 5-A) phi_8 -> O8 flow (100,000 steps, 256 & 512 bit) ===")
    d5a = os.path.join(OUT_BASE, "5A_phi_to_o8_100k")
    os.makedirs(d5a, exist_ok=True)
    flow_map = {}
    for key, v in o8_map.items():
        if key in phi8_map:
            flow_map[key] = v
        else:
            flow_map[key] = v * Fraction(1, 10)
    flow_init = os.path.join(d5a, "init_phi_eps01.tri2")
    tbio.write_bigexp_state_dec(flow_init, 8, flow_map, E=0, tau=0, prec_bits=256)

    snaps_100k = [0, 10, 20, 100, 1000, 3200, 10000, 30000, 100000]
    snaps_str = ",".join(str(x) for x in snaps_100k)
    r5a = {}
    for prec in (256, 512):
        odir = os.path.join(d5a, f"prec{prec}")
        rc, _, err = run_engine([
            "--init-file", flow_init, "--prec", str(prec), "--steps", "100000",
            "--threads", "8", "--save-steps", snaps_str, "--out-dir", odir
        ])
        if rc != 0:
            raise RuntimeError(err)
        with open(os.path.join(odir, "run_meta.json")) as f:
            meta = json.load(f)
        pts = []
        for t in snaps_100k:
            sp = os.path.join(odir, "states", f"state_tau_{t:06d}.tri2")
            d_o8, e0_frac = proj_dist_to_o8_orbit(sp, o8_map, 320)
            pts.append({
                "tau": t,
                "dist_to_O8_orbit": d_o8,
                "d_sqrt_tau": d_o8 * math.sqrt(t) if t > 0 else 0.0,
                "e0_energy_frac": round(e0_frac, 8),
            })
        r5a[f"prec{prec}"] = {
            "elapsed_sec": meta["elapsed_sec"],
            "points": pts,
        }
    r5a["two_prec_100k"] = tbio.compare_runs(
        os.path.join(d5a, "prec256"), os.path.join(d5a, "prec512"), 600
    )["snapshots"][-1]
    results["5A_phi_to_o8_100k"] = r5a

    # ------------------------------------------------------------------
    # (5-B) G2-breaking perturbations eta in {1e-6, 1e-10, 1e-14} (4000 steps)
    # ------------------------------------------------------------------
    print("=== (5-B) G2-breaking perturbations (4000 steps, 256 & 512 bit) ===")
    d5b = os.path.join(OUT_BASE, "5B_g2_break_4000")
    os.makedirs(d5b, exist_ok=True)
    r5b = {}
    for etype in ["cell_124", "gen_cos"]:
        r5b[etype] = {}
        for eta_exp in [6, 10, 14]:
            eta_label = f"1e-{eta_exp}"
            r5b[etype][eta_label] = {}
            init_p = os.path.join(d5b, f"init_{etype}_{eta_label}.tri2")
            emap = dict(o8_map)
            if etype == "cell_124":
                # (1,2,4) is an original-zero cell of O8
                emap[(1, 2, 4)] = emap.get((1, 2, 4), Fraction(0)) + Fraction(1, 10 ** eta_exp)
            else:
                with mpmath.workprec(600):
                    eta_v = mpmath.mpf(10) ** (-eta_exp)
                    # Add deterministic cos perturbation on first 20 zero cells
                    cnt = 0
                    for i in range(8):
                        for j in range(8):
                            for k in range(8):
                                if (i, j, k) not in emap:
                                    v = eta_v * mpmath.cos(1 + 2 * i + 5 * j + 11 * k)
                                    emap[(i, j, k)] = mpmath.nstr(v, 170)
                                    cnt += 1
                                    if cnt >= 20:
                                        break
                            if cnt >= 20:
                                break
                        if cnt >= 20:
                            break
            tbio.write_bigexp_state_dec(init_p, 8, emap, E=0, tau=0, prec_bits=256)

            for prec in (256, 512):
                odir = os.path.join(d5b, f"{etype}_{eta_label}_p{prec}")
                rc, _, err = run_engine([
                    "--init-file", init_p, "--prec", str(prec), "--steps", "4000",
                    "--threads", "8", "--save-steps", "0,50,100,500,4000", "--out-dir", odir
                ])
                if rc != 0:
                    raise RuntimeError(err)
                sp4000 = os.path.join(odir, "states", "state_tau_004000.tri2")
                ranks, _ = tensor_unfolding_ranks(sp4000)
                traj = tbio.load_trajectory(os.path.join(odir, "trajectory.tsv"))
                r5b[etype][eta_label][f"prec{prec}"] = {
                    "nz_4000": traj[-1]["nz"],
                    "min_e_bitlen_4000": traj[-1]["min_e_bitlen"],
                    "unfolding_ranks_4000": ranks,
                }
            r5b[etype][eta_label]["two_prec_4000"] = tbio.compare_runs(
                os.path.join(d5b, f"{etype}_{eta_label}_p256"),
                os.path.join(d5b, f"{etype}_{eta_label}_p512"),
                600,
            )["snapshots"][-1]
    results["5B_g2_break_4000"] = r5b

    results["total_elapsed_sec"] = round(time.time() - t_all, 3)
    out_json = os.path.join(OUT_BASE, "stage4_5_summary.json")
    with open(out_json, "w", encoding="utf-8") as f:
        json.dump(results, f, indent=2, ensure_ascii=False)
    print(f"=== Stages 4 & 5 Complete in {results['total_elapsed_sec']}s -> {out_json} ===")
    print(json.dumps(results, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
