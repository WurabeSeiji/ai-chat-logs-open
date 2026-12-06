#!/usr/bin/env python3
"""
N=64 Minimal Control Experiment (I0: O8xO8 unseeded, I1: O8xO8 + (0,1,0)+1/10000)
500 steps x 2 precisions (256 & 512 bit) on Unlimited-Exponent Engine (bigexp_v0_1).

Compares directly with existing float64 N=64 baseline (tri_loop_n64_512melt_run_v0 / anatomy_v0):
  - Runtime, disk usage, E(500)/3^500 vs log2(6)
  - Two-precision agreement (256 vs 512)
  - Exact nz vs dominant nz (512 vs 3072 vs 6656 vs 8192)
  - Inner 4-pair energy distribution (0,1), (2,3), (4,5), (6,7)
  - Outer x Inner SVD singular values (checks sigma_2 = 2.576e-7 origin!)
  - Post-collapse dominant 512-cell inner amplitude ratio ||M1||/||M0|| vs float64 0.760329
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
sys.path.insert(0, SCRIPT_DIR)
import tri_bigexp_io as tbio

ENGINE = os.path.join(SCRIPT_DIR, "tri_bigexp_mp_engine")
OUT_BASE = os.path.join(SCRIPT_DIR, "runs", "n64_control_bigexp_500")


def run_engine(args: list[str]) -> tuple[int, str, str]:
    p = subprocess.run([ENGINE] + args, capture_output=True, text=True)
    return p.returncode, p.stdout.strip(), p.stderr.strip()


def dir_size_mb(path: str) -> float:
    tot = 0
    for r, _, fs in os.walk(path):
        for fn in fs:
            tot += os.path.getsize(os.path.join(r, fn))
    return round(tot / (1024 * 1024), 3)


def analyze_n64_snapshot(path: str, eval_prec: int = 320) -> dict:
    """Analyze N=64 .tri2 snapshot: nz, dom_nz, inner pair fracs, outer x inner SVD, inner M1/M0 ratio."""
    st = tbio.load_bigexp_state_mpmath(path, eval_prec)
    entries = st["entries"]
    if not entries:
        return {"tau": st["tau"], "nz": 0}

    e_max = max(e for _, e in entries.values())
    min_e = min(e for _, e in entries.values())
    dom_nz = sum(1 for _, e in entries.values() if e >= e_max - 20)

    # Convert dominant + near-dominant entries (within 500 bits of e_max) into float64 for SVD & energy fractions
    # Outer index: o = (i//8, j//8, k//8) in 0..511, Inner index: u = (i%8, j%8, k%8) in 0..511
    mat = np.zeros((512, 512), dtype=np.float64)
    inner_i_e = np.zeros(8, dtype=np.float64)
    inner_j_e = np.zeros(8, dtype=np.float64)
    for (i, j, k), (m, e) in entries.items():
        de = e - e_max
        if de >= -500:
            v = float(mpmath.ldexp(m, de))
            oi = (i // 8) * 64 + (j // 8) * 8 + (k // 8)
            ui = (i % 8) * 64 + (j % 8) * 8 + (k % 8)
            mat[oi, ui] = v
            v2 = v * v
            inner_i_e[i % 8] += v2
            inner_j_e[j % 8] += v2

    tot_e = float(np.sum(inner_i_e))
    pair_fracs = {}
    if tot_e > 0:
        inner_i_e /= tot_e
        pair_fracs = {
            "(0,1)": round(float(inner_i_e[0] + inner_i_e[1]), 8),
            "(2,3)": round(float(inner_i_e[2] + inner_i_e[3]), 8),
            "(4,5)": round(float(inner_i_e[4] + inner_i_e[5]), 8),
            "(6,7)": round(float(inner_i_e[6] + inner_i_e[7]), 8),
        }

    # SVD of outer x inner (only non-zero rows/cols for speed)
    nz_rows = np.any(mat != 0.0, axis=1)
    nz_cols = np.any(mat != 0.0, axis=0)
    sub = mat[np.ix_(nz_rows, nz_cols)]
    svals = np.linalg.svd(sub, compute_uv=False)
    s_norm = svals / svals[0] if len(svals) > 0 and svals[0] > 0 else svals
    top4_s = [float(x) for x in s_norm[:4]]

    # Inner j-slice ratio ||M1||/||M0|| (meaningful when collapsed to 512 cells)
    m1_m0_ratio = None
    if inner_j_e[0] > 0 and inner_j_e[1] > 0:
        m1_m0_ratio = float(np.sqrt(inner_j_e[1] / inner_j_e[0]))

    return {
        "tau": st["tau"],
        "nz": len(entries),
        "dom_nz": dom_nz,
        "min_e_bitlen": min_e.bit_length(),
        "inner_pair_fracs": pair_fracs,
        "svd_top4_normalized": top4_s,
        "inner_j1_over_j0": m1_m0_ratio,
    }


def main():
    os.makedirs(OUT_BASE, exist_ok=True)
    t_all = time.time()

    snaps_i0 = "0,1,2,10,50,100,200,500"
    snaps_i1 = "0,1,2,10,36,45,50,60,70,75,100,150,200,300,400,500"
    run_specs = [
        ("I0_prec256", ["--init", "O8xO8", "--prec", "256", "--steps", "500", "--threads", "10", "--save-steps", snaps_i0]),
        ("I0_prec512", ["--init", "O8xO8", "--prec", "512", "--steps", "500", "--threads", "10", "--save-steps", snaps_i0]),
        ("I1_prec256", ["--init", "O8xO8", "--seed", "0,1,0,1/10000", "--prec", "256", "--steps", "500", "--threads", "10", "--save-steps", snaps_i1]),
        ("I1_prec512", ["--init", "O8xO8", "--seed", "0,1,0,1/10000", "--prec", "512", "--steps", "500", "--threads", "10", "--save-steps", snaps_i1]),
    ]

    log_lines = []
    for name, args in run_specs:
        odir = os.path.join(OUT_BASE, name)
        print(f"=== Running {name} ===", flush=True)
        rc, out, err = run_engine(args + ["--out-dir", odir])
        log_lines.append(f"=== {name} ===\n{out}")
        print(out, flush=True)
        if rc != 0:
            raise RuntimeError(f"{name} failed: {err}")

    with open(os.path.join(OUT_BASE, "run_log.txt"), "w", encoding="utf-8") as f:
        f.write("\n".join(log_lines) + "\n")

    # Analysis
    report = {}
    perf = {}
    with mpmath.workdps(200):
        target = mpmath.log(6, 2)  # O8xO8: (1/2)*log2(6) * 2 = log2(6)
        for name, _ in run_specs:
            odir = os.path.join(OUT_BASE, name)
            with open(os.path.join(odir, "run_meta.json")) as f:
                meta = json.load(f)
            kv = {}
            with open(os.path.join(odir, "E_final.txt")) as f:
                for ln in f:
                    if "=" in ln:
                        k, v = ln.strip().split("=", 1)
                        kv[k] = v
            tau_f = int(kv["tau"])
            E_f = int(kv["E_dec"])
            ratio = mpmath.mpf(E_f) / (mpmath.mpf(3) ** tau_f)
            diff = abs(ratio - target)
            digits = float(-mpmath.log10(diff)) if diff > 0 else 999.0
            perf[name] = {
                "final_tau": tau_f,
                "elapsed_sec": meta["elapsed_sec"],
                "disk_mb": dir_size_mb(odir),
                "E_bitlen": E_f.bit_length(),
                "diff_vs_log2_6": mpmath.nstr(diff, 10),
                "matching_digits": round(digits, 2),
                "status": meta["stopped_reason"],
            }
    report["performance_and_E"] = perf

    # Two-precision comparisons
    report["two_prec_I0"] = tbio.compare_runs(
        os.path.join(OUT_BASE, "I0_prec256"), os.path.join(OUT_BASE, "I0_prec512"), 600
    )
    report["two_prec_I1"] = tbio.compare_runs(
        os.path.join(OUT_BASE, "I1_prec256"), os.path.join(OUT_BASE, "I1_prec512"), 600
    )

    # Detailed I1 snapshot anatomy
    i1_anatomy = {}
    for name in ("I1_prec256", "I1_prec512"):
        st_dir = os.path.join(OUT_BASE, name, "states")
        rows = []
        for fn in sorted(f for f in os.listdir(st_dir) if f.endswith(".tri2")):
            rows.append(analyze_n64_snapshot(os.path.join(st_dir, fn)))
        i1_anatomy[name] = rows
    report["I1_anatomy"] = i1_anatomy
    report["total_elapsed_sec"] = round(time.time() - t_all, 3)

    out_json = os.path.join(OUT_BASE, "analysis_report.json")
    with open(out_json, "w", encoding="utf-8") as f:
        json.dump(report, f, indent=2, ensure_ascii=False)

    # Human-readable summary
    print("\n=== N=64 Control Experiment Summary ===")
    for k, v in perf.items():
        print(f"  {k:12s}: time={v['elapsed_sec']:7.3f}s | disk={v['disk_mb']:6.2f} MB | E_bits={v['E_bitlen']:4d} | digits_vs_log2(6)={v['matching_digits']:.2f}")
    print(f"  two_prec I0: first_k_diff={report['two_prec_I0']['first_k_diff_tau']}, first_nz_diff={report['two_prec_I0']['first_nz_diff_tau']}")
    print(f"  two_prec I1: first_k_diff={report['two_prec_I1']['first_k_diff_tau']}, first_nz_diff={report['two_prec_I1']['first_nz_diff_tau']}")
    for name in ("I1_prec256", "I1_prec512"):
        print(f"\n  [{name}]")
        for r in i1_anatomy[name]:
            if r["tau"] in (0, 36, 50, 70, 75, 100, 150, 200, 300, 400, 500):
                pf = r["inner_pair_fracs"]
                s2 = r["svd_top4_normalized"][1] if len(r["svd_top4_normalized"]) > 1 else 0.0
                print(f"    tau={r['tau']:3d} | nz={r['nz']:4d} (dom={r['dom_nz']:4d}) | min_e_bits={r['min_e_bitlen']:3d} | "
                      f"s2={s2:.3e} | (2,3)={pf['(2,3)']:.4f} (4,5)={pf['(4,5)']:.4f} (6,7)={pf['(6,7)']:.4f} | M1/M0={r['inner_j1_over_j0']:.6f}")


if __name__ == "__main__":
    main()
