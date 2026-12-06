#!/usr/bin/env python3
"""
Standalone Reproduction Script: Large-N (N=128, 256, 512) 1-Step Benchmark and I1 Pretest (2026-12-06).

Reproduces:
  1. 2-step timing benchmark for analytical background H_N = A_top (x) O8 (x) M8
     at N=128 (C2), N=256 (H4), and N=512 (O8, with 25s timeout).
  2. I1-style vacuum formation pretest:
     - N=128 (C2 x O8 x O8 + (0,1,0)+1/10000), tau=400 (256-bit) -> verifies Tri(C2)=0 collapse
     - N=256 (H4 x O8 x O8 + (0,1,0)+1/10000), tau=10 (256-bit) -> verifies expansion to nz=131072 & speed

Inputs:
  - runs/n64_control_bigexp_500/I1_prec512/states/state_tau_000400.tri2
  - tri_bigexp_mp_engine (existing binary, unmodified)

Outputs:
  - runs/repro_20261206_bench_large_N/summary.json
  - runs/repro_20261206_bench_large_N/report.txt
"""

from __future__ import annotations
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
from run_and_analyze_n64_stage2_3_probes import extract_H_and_M8, ENGINE, H_SRC

OUT_DIR = os.path.join(SCRIPT_DIR, "runs", "repro_20261206_bench_large_N")


def main():
    os.makedirs(OUT_DIR, exist_ok=True)
    t_all = time.time()
    lines = []

    def log(s: str = ""):
        lines.append(s)
        print(s, flush=True)

    log("=== Reproduction Report: Large-N Benchmark & I1 Pretest (2026-12-06) ===")
    h_unit, _, _, _ = extract_H_and_M8(H_SRC)
    O8 = make_mult_table(8)

    # 1. Analytical background 2-step benchmark (N=128, 256, 512)
    log("\n--- [1] Analytical Background 2-Step Benchmark (256-bit, 10 threads, timeout=25s) ---")
    bench_res = {}
    for d_top, N in [(2, 128), (4, 256), (8, 512)]:
        A_tab = make_mult_table(d_top)
        init_p = os.path.join(OUT_DIR, f"init_bg_N{N}.tri2")
        with mpmath.workprec(320):
            inv_s = mpmath.mpf(1) / mpmath.sqrt(d_top * d_top)
            str_map = {}
            for i0 in range(d_top):
                for j0 in range(d_top):
                    for k0 in range(d_top):
                        v0 = A_tab[i0][j0][k0]
                        if v0 == 0:
                            continue
                        for (i1, j1, k1), vh in h_unit.items():
                            str_map[(i0 * 64 + i1, j0 * 64 + j1, k0 * 64 + k1)] = mpmath.nstr(mpmath.mpf(v0) * inv_s * vh, 80)
        tbio.write_bigexp_state_dec(init_p, N, str_map, E=0, tau=0, prec_bits=256)
        odir = os.path.join(OUT_DIR, f"bench_bg_N{N}_p256")
        t0 = time.time()
        try:
            p = subprocess.run([
                ENGINE, "--init-file", init_p, "--prec", "256", "--steps", "2",
                "--threads", "10", "--save-steps", "2", "--out-dir", odir
            ], capture_output=True, text=True, timeout=25)
            dt = time.time() - t0
            bench_res[f"N{N}"] = {
                "N": N, "nz": len(str_map), "status": "completed",
                "wall_2steps_sec": round(dt, 3), "wall_per_step_sec": round(dt / 2.0, 3),
                "stdout": p.stdout.strip(),
            }
            log(f"N={N:3d} (nz={len(str_map):5d}): 2 steps in {dt:.3f}s ({dt/2:.3f} s/step) | {p.stdout.strip()}")
        except subprocess.TimeoutExpired:
            bench_res[f"N{N}"] = {"N": N, "nz": len(str_map), "status": "timeout_25s"}
            log(f"N={N:3d} (nz={len(str_map):5d}): TIMEOUT (>25s for 2 steps)")

    # 2. I1-style pretest: N=128 (tau=400) and N=256 (tau=10)
    log("\n--- [2] I1-Style Pretest: N=128 (tau=400) and N=256 (tau=10) ---")
    i1_res = {}
    for d_top, N, steps, save_list in [
        (2, 128, 400, [10, 45, 100, 200, 300, 400]),
        (4, 256, 10, [10]),
    ]:
        A_tab = make_mult_table(d_top)
        init_p = os.path.join(OUT_DIR, f"init_I1_N{N}.tri2")
        str_map = {}
        for s1 in range(d_top):
            for s2 in range(d_top):
                for s3 in range(d_top):
                    vs = A_tab[s1][s2][s3]
                    if vs == 0:
                        continue
                    for a1 in range(8):
                        for a2 in range(8):
                            for a3 in range(8):
                                va = O8[a1][a2][a3]
                                if va == 0:
                                    continue
                                vsa = vs * va
                                bi, bj, bk = s1 * 64 + a1 * 8, s2 * 64 + a2 * 8, s3 * 64 + a3 * 8
                                for b1 in range(8):
                                    for b2 in range(8):
                                        for b3 in range(8):
                                            vb = O8[b1][b2][b3]
                                            if vb != 0:
                                                str_map[(bi + b1, bj + b2, bk + b3)] = str(vsa * vb)
        tbio.write_bigexp_state_dec(init_p, N, str_map, E=0, tau=0, prec_bits=256)
        odir = os.path.join(OUT_DIR, f"I1_N{N}_tau{steps}_p256")
        t0 = time.time()
        p = subprocess.run([
            ENGINE, "--init-file", init_p, "--seed", "0,1,0,1/10000",
            "--prec", "256", "--steps", str(steps), "--threads", "10",
            "--save-steps", ",".join(str(s) for s in save_list), "--out-dir", odir
        ], capture_output=True, text=True)
        dt = time.time() - t0
        if p.returncode != 0:
            raise RuntimeError(p.stderr)
        log(f"N={N} tau={steps}: {p.stdout.strip()} (wall={dt:.2f}s, {dt/steps:.2f} s/step)")
        snaps = {}
        for s in save_list:
            st = tbio.load_bigexp_state_mpmath(os.path.join(odir, "states", f"state_tau_{s:06d}.tri2"), 128)
            entries = st["entries"]
            emax = max(e for _, e in entries.values())
            dom = [k for k, (_, e) in entries.items() if e >= emax - 20]
            cells = {}
            for (i, j, k) in dom:
                c = (i // 64, j // 64, k // 64)
                cells[str(c)] = cells.get(str(c), 0) + 1
            snaps[str(s)] = {"nz": len(entries), "dom_nz": len(dom), "cell_counts": cells}
            log(f"  N={N} tau={s:3d}: nz={len(entries):6d} dom_nz={len(dom):6d}")
        i1_res[f"N{N}_tau{steps}"] = {
            "init_nz": len(str_map), "wall_sec": round(dt, 3),
            "sec_per_step": round(dt / steps, 3), "stdout": p.stdout.strip(), "snapshots": snaps,
        }

    elapsed = round(time.time() - t_all, 3)
    log(f"\nTotal elapsed: {elapsed}s")

    summary = {
        "generated_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "elapsed_sec": elapsed,
        "analytical_bg_benchmark": bench_res,
        "i1_pretest": i1_res,
    }
    json_path = os.path.join(OUT_DIR, "summary.json")
    txt_path = os.path.join(OUT_DIR, "report.txt")
    with open(json_path, "w", encoding="utf-8") as f:
        json.dump(summary, f, indent=2, ensure_ascii=False)
    with open(txt_path, "w", encoding="utf-8") as f:
        f.write("\n".join(lines) + "\n")
    print(f"Saved -> {json_path} and {txt_path}", flush=True)


if __name__ == "__main__":
    main()
