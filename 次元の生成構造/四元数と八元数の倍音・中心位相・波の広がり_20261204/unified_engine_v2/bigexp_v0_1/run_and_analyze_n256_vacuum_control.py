#!/usr/bin/env python3
"""
N=256 (H4 x O8 x O8 + (0,1,0)+1/10000) Vacuum Formation Control Experiment up to tau=400 (256-bit).
Directly compares the naturally evolved tau=400 state against the analytically constructed H256
(runs/n256_inits_v1/init_vacuum.tri2).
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

ENGINE = os.path.join(SCRIPT_DIR, "tri_bigexp_mp_engine")
INIT_I1 = os.path.join(SCRIPT_DIR, "runs", "bench_i1_vacuum", "init_I1_N256.tri2")
ANALYTIC_VAC = os.path.join(SCRIPT_DIR, "runs", "n256_inits_v1", "init_vacuum.tri2")
OUT_BASE = os.path.join(SCRIPT_DIR, "runs", "n256_vacuum_control_tau400")


def analyze_n256_snapshot(path: str) -> dict:
    st = tbio.load_bigexp_state_mpmath(path, 160)
    entries = st["entries"]
    if not entries:
        return {"tau": st["tau"], "nz": 0}

    emax = max(e for _, e in entries.values())
    dom_nz = sum(1 for _, e in entries.values() if e >= emax - 20)

    cell_e = np.zeros(4, dtype=np.float64)
    cell_triple_e = {}
    inner_pair_e = np.zeros(4, dtype=np.float64)
    site_e = np.zeros(8, dtype=np.float64)

    # For outer (H4 x O8) structure check: collect energy per (s1,s2,s3,a1,a2,a3)
    # and check sign/amplitude overlap with H4 x O8
    outer_vec = {}
    inner_blocks = {}

    for (i, j, k), (m, e) in entries.items():
        de = e - emax
        if de < -300:
            continue
        v = float(mpmath.ldexp(m, de))
        v2 = v * v
        s1, s2, s3 = i // 64, j // 64, k // 64
        a1, a2, a3 = (i % 64) // 8, (j % 64) // 8, (k % 64) // 8
        u1, u2, u3 = i % 8, j % 8, k % 8

        cell_e[s1] += v2
        ct = (s1, s2, s3)
        cell_triple_e[ct] = cell_triple_e.get(ct, 0.0) + v2
        site_e[a1] += v2
        inner_pair_e[u1 // 2] += v2

        if de >= -20:
            okey = (s1, s2, s3, a1, a2, a3)
            outer_vec[okey] = outer_vec.get(okey, 0.0) + v2
            ukey = (u1, u2, u3)
            if okey not in inner_blocks:
                inner_blocks[okey] = {}
            inner_blocks[okey][ukey] = v

    tot = float(np.sum(cell_e))
    cell_fracs = [round(float(x / tot), 6) for x in cell_e] if tot > 0 else [0.0] * 4
    site_fracs = [round(float(x / tot), 6) for x in site_e] if tot > 0 else [0.0] * 8
    pair_fracs = {
        "(0,1)": round(float(inner_pair_e[0] / tot), 6),
        "(2,3)": round(float(inner_pair_e[1] / tot), 6),
        "(4,5)": round(float(inner_pair_e[2] / tot), 6),
        "(6,7)": round(float(inner_pair_e[3] / tot), 6),
    } if tot > 0 else {}

    # Check outer x inner rank-1 purity via SVD on active outer keys x active inner keys
    r1_purity = 0.0
    h4o8_overlap = 0.0
    if inner_blocks:
        okeys = sorted(inner_blocks.keys())
        ukeys = sorted({uk for blk in inner_blocks.values() for uk in blk.keys()})
        uidx = {uk: idx for idx, uk in enumerate(ukeys)}
        mat = np.zeros((len(okeys), len(ukeys)), dtype=np.float64)
        for ri, ok in enumerate(okeys):
            for uk, val in inner_blocks[ok].items():
                mat[ri, uidx[uk]] = val
        u_s, svals, _ = np.linalg.svd(mat, full_matrices=False)
        if len(svals) > 0 and np.sum(svals ** 2) > 0:
            r1_purity = float((svals[0] ** 2) / np.sum(svals ** 2))
            # Overlap of dominant outer vector u_s[:, 0] with H4 x O8
            H4 = make_mult_table(4)
            O8 = make_mult_table(8)
            ref = np.array([float(H4[s1][s2][s3] * O8[a1][a2][a3]) for (s1, s2, s3, a1, a2, a3) in okeys], dtype=np.float64)
            # Full H4 x O8 has norm sqrt(16 * 64) = 32
            h4o8_overlap = float(abs(np.dot(u_s[:, 0], ref)) / 32.0)

    return {
        "tau": st["tau"],
        "exact_nz": len(entries),
        "dom_nz": dom_nz,
        "active_cell_triples": len([k for k, v in cell_triple_e.items() if v / tot > 1e-6]) if tot > 0 else 0,
        "cell_fracs": cell_fracs,
        "site_fracs": site_fracs,
        "inner_pair_fracs": pair_fracs,
        "outer_x_inner_r1_purity": round(r1_purity, 8),
        "outer_H4xO8_overlap": round(h4o8_overlap, 8),
    }


def main():
    os.makedirs(OUT_BASE, exist_ok=True)
    t0 = time.time()
    save_steps = [0, 10, 36, 45, 100, 200, 300, 400]
    save_str = ",".join(str(s) for s in save_steps)

    odir = os.path.join(OUT_BASE, "I1_N256_p256")
    print(f"=== Running N=256 I1 control to tau=400 (256-bit, 10 threads) ===", flush=True)
    p = subprocess.run([
        ENGINE, "--init-file", INIT_I1, "--seed", "0,1,0,1/10000",
        "--prec", "256", "--steps", "400", "--threads", "10",
        "--save-steps", save_str, "--out-dir", odir
    ], capture_output=True, text=True)
    print(p.stdout.strip(), flush=True)
    if p.returncode != 0:
        raise RuntimeError(p.stderr)

    results = {"save_steps": save_steps, "snapshots": {}}
    for s in save_steps:
        sp = os.path.join(odir, "states", f"state_tau_{s:06d}.tri2")
        info = analyze_n256_snapshot(sp)
        results["snapshots"][str(s)] = info
        print(
            "tau=%3d | nz=%6d dom=%6d | cells=%s | pairs=%s | r1=%.6f H4xO8_ov=%.6f"
            % (
                s, info["exact_nz"], info["dom_nz"], info["cell_fracs"],
                info["inner_pair_fracs"], info["outer_x_inner_r1_purity"], info["outer_H4xO8_overlap"]
            ),
            flush=True,
        )

    # Also analyze analytic vacuum for side-by-side reference
    results["analytic_vacuum_ref"] = analyze_n256_snapshot(ANALYTIC_VAC)
    results["elapsed_sec"] = round(time.time() - t0, 2)
    out_json = os.path.join(OUT_BASE, "summary.json")
    with open(out_json, "w", encoding="utf-8") as f:
        json.dump(results, f, indent=2, ensure_ascii=False)
    print(f"\nDone in {results['elapsed_sec']}s -> {out_json}", flush=True)


if __name__ == "__main__":
    main()
