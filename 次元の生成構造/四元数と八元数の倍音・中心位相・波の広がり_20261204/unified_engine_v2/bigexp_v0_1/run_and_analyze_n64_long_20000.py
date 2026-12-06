#!/usr/bin/env python3
"""
N=64 Long-Run Milestone Series (10,000 & 20,000 steps) on Unified BigExp Engine (bigexp_v0_1).
Aligns N=64 milestones (10,000 / 20,000) with N=8 milestones and Rapid K (1,000 / 5,000 / 6,541 / 10,000).
Runs C1_natural_case2 (nz=512) and C2_explicit_seed (nz=513->1024) for 20,000 steps at 256 & 512 bit.
"""

from __future__ import annotations
import json
import os
import subprocess
import sys
import time
import numpy as np

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
REF_DIR = "/Users/kiharahanakira/GitHub/ai-chat-logs-open/次元の生成構造/三次元正方配列の積と自己無撞着_20261127"

sys.path.insert(0, SCRIPT_DIR)
sys.path.insert(0, REF_DIR)

import tri_bigexp_io as tbio
from bm_product_algebra_tables_v0 import make_mult_table
from run_and_analyze_n64_groupC import analyze_d1_snapshot

ENGINE = os.path.join(SCRIPT_DIR, "tri_bigexp_mp_engine")
GROUPC_DIR = os.path.join(SCRIPT_DIR, "runs", "n64_groupC")
OUT_BASE = os.path.join(SCRIPT_DIR, "runs", "n64_long_20000")


def run_engine(args: list[str]) -> tuple[int, str, str]:
    p = subprocess.run([ENGINE] + args, capture_output=True, text=True)
    return p.returncode, p.stdout.strip(), p.stderr.strip()


def max_exp_bitlen(snap_path: str) -> int:
    st = tbio.load_bigexp_state_mpmath(snap_path, 128)
    exps = [abs(e) for _, e in st["entries"].values()]
    return max(exps).bit_length() if exps else 0


def main():
    os.makedirs(OUT_BASE, exist_ok=True)
    t0 = time.time()
    O8 = np.array(make_mult_table(8), dtype=np.float64)
    active_ac = [2, 3]

    init_c1 = os.path.join(GROUPC_DIR, "init_C1_natural_case2.tri2")
    init_c2 = os.path.join(GROUPC_DIR, "init_C2_explicit_seed.tri2")
    save_steps = [0, 1000, 5000, 6541, 10000, 20000]
    save_str = ",".join(str(s) for s in save_steps)

    summary = {"active_ac": active_ac, "milestones": save_steps}

    for tag, init_path in [("C1_natural_case2", init_c1), ("C2_explicit_seed", init_c2)]:
        print(f"=== Running {tag} (20,000 steps, 256 & 512 bit) ===", flush=True)
        res_tag = {}
        for prec in (256, 512):
            odir = os.path.join(OUT_BASE, f"{tag}_20000_p{prec}")
            t_run = time.time()
            rc, out, err = run_engine([
                "--init-file", init_path, "--prec", str(prec), "--steps", "20000",
                "--threads", "10", "--save-steps", save_str, "--out-dir", odir
            ])
            elapsed = round(time.time() - t_run, 3)
            print(f"  {tag} p={prec}: {out} (wall={elapsed}s)", flush=True)
            if rc != 0:
                raise RuntimeError(err)

            traj = tbio.load_trajectory(os.path.join(odir, "trajectory.tsv"))
            snaps = {}
            for s in save_steps:
                snap_p = os.path.join(odir, "states", f"state_tau_{s:06d}.tri2")
                d1 = analyze_d1_snapshot(snap_p, active_ac, O8)
                d1["max_abs_e_bitlen"] = max_exp_bitlen(snap_p)
                if s > 0:
                    eff = 2.0 ** (traj[s]["k_tri"] + traj[s]["norm_log2"] - 3.0 * traj[s - 1]["norm_log2"])
                    d1["eff_tri_norm"] = round(eff, 8)
                snaps[f"tau{s}"] = d1
            res_tag[f"prec{prec}"] = {
                "elapsed_sec": elapsed,
                "snapshots": snaps,
            }
        summary[tag] = res_tag

    summary["total_elapsed_sec"] = round(time.time() - t0, 3)
    out_json = os.path.join(OUT_BASE, "n64_long_20000_summary.json")
    with open(out_json, "w", encoding="utf-8") as f:
        json.dump(summary, f, indent=2, ensure_ascii=False)
    print(f"=== N=64 Long 20,000 Complete in {summary['total_elapsed_sec']}s -> {out_json} ===")
    print(json.dumps(summary, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
