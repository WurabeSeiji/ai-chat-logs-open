#!/usr/bin/env python3
"""
Stage 2: Rapid 1 (Complex / O8 Imaginary 512 Defects & Long-Term 1000-Step Check)
on Unlimited-Exponent Multiprecision Engine (bigexp_v0_1 --complex).

Experiments:
  (2-A) All 512 imaginary 1-cell defects of O8 (+1/10000 j), 150 steps, 256 & 512 bit
        Snapshots at tau = 45 and tau = 150.
  (2-B) Long-term (1000 steps) representative checks for:
        - 32-cell type (j != 0 and i != k, e.g. (0,1,2))
        - 8-cell fixed-point type (j == 0 or i == k, e.g. (0,0,1) and (0,1,0))
"""

from __future__ import annotations
import concurrent.futures
import json
import os
import subprocess
import sys
import time
import mpmath

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
REF_DIR = "/Users/kiharahanakira/GitHub/ai-chat-logs-open/次元の生成構造/三次元正方配列の積と自己無撞着_20261127"

sys.path.insert(0, SCRIPT_DIR)
sys.path.insert(0, REF_DIR)

import tri_bigexp_io as tbio
from bm_product_algebra_tables_v0 import make_mult_table

ENGINE = os.path.join(SCRIPT_DIR, "tri_bigexp_mp_engine")
OUT_BASE = os.path.join(SCRIPT_DIR, "runs", "stage2_rapid1_complex")


def run_engine(args: list[str]) -> tuple[int, str, str]:
    p = subprocess.run([ENGINE] + args, capture_output=True, text=True)
    return p.returncode, p.stdout.strip(), p.stderr.strip()


def load_complex_tri2_dom(path: str) -> tuple[int, int, list[tuple[int, int, int]]]:
    """Fast parser for BIGEXP_COMPLEX_HEX: returns (exact_nz, dom_nz, dom_keys)."""
    entries = []
    with open(path, "r", encoding="utf-8") as f:
        for line in f:
            if line.startswith("FORMAT"):
                break
        for line in f:
            parts = line.split()
            if len(parts) != 7:
                continue
            i, j, k = int(parts[0]), int(parts[1]), int(parts[2])
            rm, re = parts[3], int(parts[4])
            im, ie = parts[5], int(parts[6])
            if rm == "0" and im == "0":
                continue
            if rm == "0":
                em = ie
            elif im == "0":
                em = re
            else:
                em = re if re >= ie else ie
            entries.append(((i, j, k), em))
    if not entries:
        return 0, 0, []
    e_max = max(em for _, em in entries)
    dom_keys = sorted(key for key, em in entries if em >= e_max - 20)
    return len(entries), len(dom_keys), dom_keys


def _run_one_imag_defect(task: tuple[int, int, int, int, str]) -> dict:
    i, j, k, prec, base = task
    odir = os.path.join(base, f"p{prec}", f"c_{i}_{j}_{k}")
    rc, _, err = run_engine([
        "--init", "O8",
        "--seed-imag", f"{i},{j},{k},1/10000",
        "--prec", str(prec),
        "--steps", "150",
        "--threads", "1",
        "--save-steps", "45,150",
        "--out-dir", odir,
    ])
    if rc != 0:
        raise RuntimeError(f"Imag defect ({i},{j},{k}) prec={prec} failed: {err}")
    with open(os.path.join(odir, "run_meta.json")) as f:
        meta = json.load(f)
    nz45, dom45, keys45 = load_complex_tri2_dom(os.path.join(odir, "states", "state_tau_000045.tri2"))
    nz150, dom150, keys150 = load_complex_tri2_dom(os.path.join(odir, "states", "state_tau_000150.tri2"))
    return {
        "cell": [i, j, k],
        "prec": prec,
        "stopped_reason": meta["stopped_reason"],
        "nz_45": nz45,
        "dom_45": dom45,
        "keys_45": keys45 if dom45 <= 64 else keys45[:16],
        "nz_150": nz150,
        "dom_150": dom150,
        "keys_150": keys150 if dom150 <= 64 else keys150[:16],
    }


def run_2a_imag_512() -> dict:
    base = os.path.join(OUT_BASE, "2A_o8_imag_512")
    os.makedirs(base, exist_ok=True)
    O8 = make_mult_table(8)

    tasks = [(i, j, k, prec, base)
             for prec in (256, 512)
             for i in range(8) for j in range(8) for k in range(8)]
    t0 = time.time()
    by_prec = {256: {}, 512: {}}
    with concurrent.futures.ThreadPoolExecutor(max_workers=10) as ex:
        for r in ex.map(_run_one_imag_defect, tasks):
            by_prec[r["prec"]][tuple(r["cell"])] = r
    elapsed = time.time() - t0

    nz_orig = [(i, j, k) for i in range(8) for j in range(8) for k in range(8) if O8[i][j][k] != 0]
    zero_orig = [(i, j, k) for i in range(8) for j in range(8) for k in range(8) if O8[i][j][k] == 0]

    def agg(cells):
        h45_256, h45_512 = {}, {}
        h150_256, h150_512 = {}, {}
        same_sup_45 = 0
        same_sup_150 = 0
        cond_match_150 = 0  # (j==0 or i==k) -> dom_150==8, else dom_150==32
        for c in cells:
            r2, r5 = by_prec[256][c], by_prec[512][c]
            h45_256[str(r2["dom_45"])] = h45_256.get(str(r2["dom_45"]), 0) + 1
            h45_512[str(r5["dom_45"])] = h45_512.get(str(r5["dom_45"]), 0) + 1
            h150_256[str(r2["dom_150"])] = h150_256.get(str(r2["dom_150"]), 0) + 1
            h150_512[str(r5["dom_150"])] = h150_512.get(str(r5["dom_150"]), 0) + 1
            if r2["dom_45"] == r5["dom_45"] and r2["keys_45"] == r5["keys_45"]:
                same_sup_45 += 1
            if r2["dom_150"] == r5["dom_150"] and r2["keys_150"] == r5["keys_150"]:
                same_sup_150 += 1
            i, j, k = c
            if (j == 0 or i == k) and r5["dom_150"] == 8:
                cond_match_150 += 1
            elif not (j == 0 or i == k) and r5["dom_150"] == 32:
                cond_match_150 += 1
        return {
            "count": len(cells),
            "dom45_hist_256": h45_256,
            "dom45_hist_512": h45_512,
            "dom150_hist_256": h150_256,
            "dom150_hist_512": h150_512,
            "same_support_45": same_sup_45,
            "same_support_150": same_sup_150,
            "branch_rule_match_at_150_prec512": cond_match_150,
        }

    return {
        "total_runs": len(tasks),
        "elapsed_sec": round(elapsed, 3),
        "zero_annihilation": {
            "prec256": sum(1 for r in by_prec[256].values() if r["stopped_reason"] != "completed"),
            "prec512": sum(1 for r in by_prec[512].values() if r["stopped_reason"] != "completed"),
        },
        "orig_nonzero_64": agg(nz_orig),
        "orig_zero_448": agg(zero_orig),
    }


def run_2b_long_reps() -> dict:
    """Long-term (1000 steps) checks for 32-cell type and 8-cell fixed-point type."""
    base = os.path.join(OUT_BASE, "2B_long_reps")
    os.makedirs(base, exist_ok=True)
    reps = {
        "type32_0_1_2": (0, 1, 2),
        "type8_0_0_1": (0, 0, 1),
        "type8_0_1_0": (0, 1, 0),
    }
    res = {}
    for name, (i, j, k) in reps.items():
        res[name] = {}
        for prec in (256, 512):
            odir = os.path.join(base, f"{name}_prec{prec}")
            rc, _, err = run_engine([
                "--init", "O8",
                "--seed-imag", f"{i},{j},{k},1/10000",
                "--prec", str(prec),
                "--steps", "1000",
                "--threads", "8",
                "--save-steps", "45,100,150,200,300,500,1000",
                "--out-dir", odir,
            ])
            if rc != 0:
                raise RuntimeError(err)
            traj = tbio.load_trajectory(os.path.join(odir, "trajectory.tsv"))
            snaps_info = {}
            for t in [45, 100, 150, 200, 300, 500, 1000]:
                nz, dom, _ = load_complex_tri2_dom(os.path.join(odir, "states", f"state_tau_{t:06d}.tri2"))
                snaps_info[str(t)] = {"nz": nz, "dom_nz": dom}
            res[name][f"prec{prec}"] = {
                "snaps": snaps_info,
                "final_min_e_bitlen": traj[-1]["min_e_bitlen"],
                "final_min_e_log10_abs": traj[-1]["min_e_log10_abs"],
            }
    return res


def main():
    os.makedirs(OUT_BASE, exist_ok=True)
    t0 = time.time()
    print("=== Running (2-A) O8 Imaginary 512 Defects x 2 prec (150 steps) ===")
    r2a = run_2a_imag_512()
    print("=== Running (2-B) Long-Term 1000-Step Representatives ===")
    r2b = run_2b_long_reps()
    full = {
        "total_elapsed_sec": round(time.time() - t0, 3),
        "2A_o8_imag_512": r2a,
        "2B_long_reps": r2b,
    }
    out_json = os.path.join(OUT_BASE, "stage2_summary.json")
    with open(out_json, "w", encoding="utf-8") as f:
        json.dump(full, f, indent=2, ensure_ascii=False)
    print(f"=== Stage 2 Complete in {full['total_elapsed_sec']}s -> {out_json} ===")
    print(json.dumps(full, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
