#!/usr/bin/env python3
"""
N64-Stage 1: Rapid 2 & Rapid 4 (Case 1 Strict Direct-Product vs Non-Product Seed)
on Unified Unlimited-Exponent Engine (bigexp_v0_1).

Uses H extracted from runs/n64_control_bigexp_500/I1_prec512/states/state_tau_000400.tri2
(no hardcoded inner indices).

Experiments:
  (A) Strict direct product: (O8 + (0,1,0)+1/10000) (x) M8_pure, 100 steps, 256 & 512 bit.
      Tests whether rank stays strictly 1 (s2 = 0) without float64 rounding seed.
  (B) Non-product explicit seed: H_pure + (1/10000)*e_(0,1,0) (Rapid 4 Q2(2) type), 100 steps, 256 & 512 bit.
      Tests whether rank-2 Bell-like lock (s1 = s2 = 1/sqrt(2)) emerges strictly from explicit seed.
"""

from __future__ import annotations
from fractions import Fraction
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

ENGINE = os.path.join(SCRIPT_DIR, "tri_bigexp_mp_engine")
H_SRC = os.path.join(SCRIPT_DIR, "runs", "n64_control_bigexp_500", "I1_prec512", "states", "state_tau_000400.tri2")
OUT_BASE = os.path.join(SCRIPT_DIR, "runs", "n64_stage1_case1")


def run_engine(args: list[str]) -> tuple[int, str, str]:
    p = subprocess.run([ENGINE] + args, capture_output=True, text=True)
    return p.returncode, p.stdout.strip(), p.stderr.strip()


def extract_pure_M8_from_H(h_path: str) -> tuple[dict, list[int]]:
    """
    Extract exact dominant 8-cell inner factor M8 from H (outer = O8) without hardcoding indices.
    For each inner (a,b,c) where outer (0,0,0) has dominant entry, extract the mpmath value.
    """
    st = tbio.load_bigexp_state_mpmath(h_path, 600)
    entries = st["entries"]
    emax = max(e for _, e in entries.values())
    m8_entries = {}
    with mpmath.workprec(600):
        # Outer (0,0,0) corresponds to i<8, j<8, k<8, where O8[0,0,0] = +1
        for (i, j, k), (m, e) in entries.items():
            if i < 8 and j < 8 and k < 8 and e >= emax - 20:
                m8_entries[(i, j, k)] = mpmath.ldexp(m, e - emax)
    active_ac = sorted(set(i for (i, j, k) in m8_entries.keys()))
    return m8_entries, active_ac


def svd_top4(snap_path: str) -> tuple[int, int, list[float]]:
    st = tbio.load_bigexp_state_mpmath(snap_path, 320)
    entries = st["entries"]
    emax = max(e for _, e in entries.values())
    dom_nz = sum(1 for _, e in entries.values() if e >= emax - 20)
    mat = np.zeros((512, 512), dtype=np.float64)
    for (i, j, k), (m, e) in entries.items():
        if e - emax >= -500:
            v = float(mpmath.ldexp(m, e - emax))
            oi = (i // 8) * 64 + (j // 8) * 8 + (k // 8)
            ui = (i % 8) * 64 + (j % 8) * 8 + (k % 8)
            mat[oi, ui] = v
    nz_r = np.any(mat != 0.0, axis=1)
    nz_c = np.any(mat != 0.0, axis=0)
    s = np.linalg.svd(mat[np.ix_(nz_r, nz_c)], compute_uv=False)
    sn = (s / np.linalg.norm(s)) if np.linalg.norm(s) > 0 else s
    top4 = [float(x) for x in sn[:4]]
    while len(top4) < 4:
        top4.append(0.0)
    return len(entries), dom_nz, top4


def main():
    os.makedirs(OUT_BASE, exist_ok=True)
    t0 = time.time()
    O8 = make_mult_table(8)
    m8_map, active_ac = extract_pure_M8_from_H(H_SRC)
    print(f"Extracted M8: nz={len(m8_map)}, active a,c={active_ac}")

    # Build Case A: strict direct product (O8 + (0,1,0)+1/10000) (x) M8
    # Build Case B: H_pure (= O8 (x) M8) + (1/10000) * e_(0,1,0) [non-product seed]
    caseA_map = {}
    caseB_map = {}
    with mpmath.workprec(600):
        eps = mpmath.mpf(1) / 10000
        for i1 in range(8):
            for j1 in range(8):
                for k1 in range(8):
                    vo = mpmath.mpf(O8[i1][j1][k1])
                    vo_seed = vo + (eps if (i1, j1, k1) == (0, 1, 0) else mpmath.mpf(0))
                    if vo == 0 and vo_seed == 0:
                        continue
                    for (i2, j2, k2), vm in m8_map.items():
                        key = (i1 * 8 + i2, j1 * 8 + j2, k1 * 8 + k2)
                        if vo_seed != 0:
                            caseA_map[key] = mpmath.nstr(vo_seed * vm, 170)
                        if vo != 0:
                            caseB_map[key] = mpmath.nstr(vo * vm, 170)
        # Non-product single-cell seed for Case B on an outer-zero / inner-active cell:
        # Pick (0, 8+active_ac[0], active_ac[0]) or (0, 8, 0) -- match Rapid 4 Q2(2): single cell (0,1,0)
        cur_b = mpmath.mpf(caseB_map.get((0, 1, 0), "0"))
        caseB_map[(0, 1, 0)] = mpmath.nstr(cur_b + eps, 170)

    initA = os.path.join(OUT_BASE, "init_caseA_strict_prod.tri2")
    initB = os.path.join(OUT_BASE, "init_caseB_nonprod_seed.tri2")
    tbio.write_bigexp_state_dec(initA, 64, caseA_map, E=0, tau=0, prec_bits=512)
    tbio.write_bigexp_state_dec(initB, 64, caseB_map, E=0, tau=0, prec_bits=512)

    snaps = "0,10,30,50,60,84,100"
    res = {"active_ac_from_H512": active_ac}
    for cname, init_p in [("caseA_strict_prod", initA), ("caseB_nonprod_seed", initB)]:
        res[cname] = {}
        for prec in (256, 512):
            odir = os.path.join(OUT_BASE, f"{cname}_p{prec}")
            print(f"=== Running {cname} prec={prec} (100 steps) ===", flush=True)
            rc, out, err = run_engine([
                "--init-file", init_p, "--prec", str(prec), "--steps", "100",
                "--threads", "10", "--save-steps", snaps, "--out-dir", odir
            ])
            print(out, flush=True)
            if rc != 0:
                raise RuntimeError(err)
            srows = []
            for t in [0, 10, 30, 50, 60, 84, 100]:
                nz, dom, top4 = svd_top4(os.path.join(odir, "states", f"state_tau_{t:06d}.tri2"))
                srows.append({"tau": t, "nz": nz, "dom_nz": dom, "svd_top4": top4})
            res[cname][f"prec{prec}"] = srows
        res[cname]["two_prec"] = tbio.compare_runs(
            os.path.join(OUT_BASE, f"{cname}_p256"),
            os.path.join(OUT_BASE, f"{cname}_p512"),
            600,
        )

    res["total_elapsed_sec"] = round(time.time() - t0, 3)
    out_json = os.path.join(OUT_BASE, "n64_stage1_summary.json")
    with open(out_json, "w", encoding="utf-8") as f:
        json.dump(res, f, indent=2, ensure_ascii=False)
    print(f"=== N64-Stage 1 Complete in {res['total_elapsed_sec']}s ===")
    for cname in ("caseA_strict_prod", "caseB_nonprod_seed"):
        print(f"\n[{cname}] first_k_diff={res[cname]['two_prec']['first_k_diff_tau']}")
        for prec in (256, 512):
            print(f"  prec={prec}:")
            for r in res[cname][f"prec{prec}"]:
                s = r["svd_top4"]
                print(f"    tau={r['tau']:3d} | nz={r['nz']:4d} (dom={r['dom_nz']:4d}) | s=({s[0]:.6f}, {s[1]:.3e}, {s[2]:.3e}, {s[3]:.3e})")


if __name__ == "__main__":
    main()
