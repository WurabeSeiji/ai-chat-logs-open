#!/usr/bin/env python3
"""
Standalone Verification Script: Phase-Difference 3^tau Harmonic Sharpening Test (2026-12-07).

Tests Claude Code's scalar-model prediction:
  (a + b*exp(i*delta))^{3^tau} -> all harmonics 0..3^tau (including even) and peak width ~ 1/sqrt(3^tau)
on the actual 3-tensor Tri(T) engine (tri_bigexp_mp_engine, 512-bit, no randomness).

Experiments:
  Test 1A (N=8, O8 split into H4 16 edges + complement 48 edges with phase exp(i*delta)):
    T0(delta) = O8|_{H4} + exp(i*delta) * O8|_{comp}, tau=1..10
  Test 1B (N=4, H4 split into C2 4 edges + complement 12 edges with phase exp(i*delta)):
    T0(delta) = H4|_{C2} + exp(i*delta) * H4|_{comp}, tau=1..10
  Test 2  (N=64, stable background H = O8 x M8 with outer O8 split into H4 + exp(i*delta)*comp):
    T0(delta) = (O8|_{H4} + exp(i*delta) * O8|_{comp})/8 (x) M8_unit, tau=1..10

For each delta and tau, computes exact raw log2 Frobenius norm:
    L(tau; delta) = E(tau; delta) + norm_log2(tau; delta)
where E(tau) is reconstructed exactly from k_tri via E(tau) = 3*E(tau-1) + k_tri(tau),
and measures:
  - Peak curvature c(tau) = -(L(tau; delta_small) - L(tau; 0)) / delta_small^2 (in rad^-2)
  - Curvature growth ratio c(tau) / c(tau-1) (scalar model predicts exact 3.000)
  - Half-width delta_half(tau) = 1 / sqrt(c(tau)) (where relative amplitude drops to 1/2)
  - Even vs odd harmonic content in L(tau; delta) over [0, 180 deg]

Outputs:
  - runs/phase_diff_3tau_sharpening_v1/summary.json
  - runs/phase_diff_3tau_sharpening_v1/report.txt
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

import tri_bigexp_io as tbio
from bm_product_algebra_tables_v0 import make_mult_table
from run_and_analyze_n64_stage2_3_probes import extract_H_and_M8, ENGINE, H_SRC

OUT_DIR = os.path.join(SCRIPT_DIR, "runs", "phase_diff_3tau_sharpening_v1")


def reconstruct_raw_log2_norms(traj_path: str) -> dict[int, float]:
    """Return exact log2(||Tri^tau(T0)||_F) = E(tau) + norm_log2(tau) from trajectory.tsv."""
    rows = tbio.load_trajectory(traj_path)
    E = 0
    out = {}
    for row in rows:
        tau = int(row["tau"])
        if tau > 0:
            E = 3 * E + int(row["k_tri"])
        nl2 = row["norm_log2"]
        if math.isfinite(nl2):
            out[tau] = float(E) + nl2
        else:
            out[tau] = float("-inf")
    return out


def run_split_phase_sweep(
    tag: str,
    N: int,
    part1: dict,
    part2: dict,
    deltas_deg: list[float],
    steps: int = 10,
    prec: int = 512,
) -> dict:
    """Run T0(delta) = part1 + exp(i*delta)*part2 across deltas_deg and return L(tau; delta)."""
    sub_dir = os.path.join(OUT_DIR, tag)
    os.makedirs(sub_dir, exist_ok=True)
    res = {}
    for deg in deltas_deg:
        dtag = f"d{deg:.4f}".replace(".", "p")
        init_re_p = os.path.join(sub_dir, f"init_{dtag}.tri2")
        with mpmath.workprec(600):
            rad = mpmath.mpf(str(deg)) * mpmath.pi / 180
            c = mpmath.cos(rad)
            s = mpmath.sin(rad)
            re_map = dict(part1)
            if abs(c) > mpmath.mpf("1e-100"):
                for k, v in part2.items():
                    re_map[k] = re_map.get(k, mpmath.mpf(0)) + c * v
            str_re = {k: mpmath.nstr(v, 170) for k, v in re_map.items() if v != 0}
            imag_args = []
            if abs(s) > mpmath.mpf("1e-100"):
                for (i, j, k), v in sorted(part2.items()):
                    if v != 0:
                        imag_args += ["--seed-imag", f"{i},{j},{k},{mpmath.nstr(s * v, 170)}"]

        tbio.write_bigexp_state_dec(init_re_p, N, str_re, E=0, tau=0, prec_bits=prec)
        odir = os.path.join(sub_dir, f"run_{dtag}")
        p = subprocess.run([
            ENGINE, "--init-file", init_re_p, *imag_args,
            "--prec", str(prec), "--steps", str(steps), "--threads", "10",
            "--save-steps", f"0,{steps}", "--out-dir", odir
        ], capture_output=True, text=True)
        if p.returncode != 0:
            raise RuntimeError(f"{tag} deg={deg} failed: {p.stderr}")
        norms = reconstruct_raw_log2_norms(os.path.join(odir, "trajectory.tsv"))
        res[f"{deg:.4f}"] = {"deg": deg, "rad": math.radians(deg), "log2_norms": {str(k): v for k, v in norms.items()}}
    return res


def analyze_sweep(tag: str, sweep: dict, small_deg: float, steps: int, log_fn) -> dict:
    """Compute curvature c(tau), growth ratio c(tau)/c(tau-1), half-width, and L(tau; 90, 180)."""
    k0 = f"{0.0:.4f}"
    ks = f"{small_deg:.4f}"
    k90 = f"{90.0:.4f}"
    k180 = f"{180.0:.4f}"
    d_rad = math.radians(small_deg)

    log_fn(f"\n=== {tag} (small_deg={small_deg} deg = {d_rad:.6e} rad) ===")
    log_fn("tau |  dL(small)      c(tau)[rad^-2]  c(t)/c(t-1) | half_width[deg]  ratio_hw | dL(90deg)     dL(180deg)")
    prev_c = None
    prev_hw = None
    rows = {}
    for tau in range(1, steps + 1):
        st = str(tau)
        L0 = sweep[k0]["log2_norms"][st]
        Ls = sweep[ks]["log2_norms"][st]
        L90 = sweep[k90]["log2_norms"][st] if k90 in sweep else float("nan")
        L180 = sweep[k180]["log2_norms"][st] if k180 in sweep else float("nan")
        dLs = Ls - L0
        c_tau = -dLs / (d_rad * d_rad) if d_rad > 0 else 0.0
        ratio_c = (c_tau / prev_c) if (prev_c is not None and prev_c > 0) else 0.0
        hw_rad = (1.0 / math.sqrt(c_tau)) if c_tau > 0 else float("inf")
        hw_deg = math.degrees(hw_rad) if math.isfinite(hw_rad) else float("inf")
        ratio_hw = (prev_hw / hw_deg) if (prev_hw is not None and math.isfinite(hw_deg) and hw_deg > 0) else 0.0
        dL90 = L90 - L0
        dL180 = L180 - L0
        rows[st] = {
            "dL_small": dLs,
            "c_tau_rad_m2": c_tau,
            "c_ratio": ratio_c,
            "half_width_deg": hw_deg,
            "hw_shrink_ratio": ratio_hw,
            "dL_90deg": dL90,
            "dL_180deg": dL180,
        }
        log_fn("%3d | %+13.6e  %14.6e  %10.5f | %14.5f  %8.5f | %+12.3f  %+12.3f" % (
            tau, dLs, c_tau, ratio_c, hw_deg, ratio_hw, dL90, dL180
        ))
        prev_c = c_tau
        prev_hw = hw_deg
    return rows


def main():
    os.makedirs(OUT_DIR, exist_ok=True)
    t0 = time.time()
    lines = []

    def log(s: str = ""):
        lines.append(s)
        print(s, flush=True)

    O8 = make_mult_table(8)
    H4 = make_mult_table(4)
    _, m8_unit, _, _ = extract_H_and_M8(H_SRC)

    with mpmath.workprec(600):
        # Test 1A: N=8, O8 split into H4 (16 edges) and complement (48 edges)
        o8_h4, o8_comp = {}, {}
        for i in range(8):
            for j in range(8):
                for k in range(8):
                    v = O8[i][j][k]
                    if v == 0:
                        continue
                    if i < 4 and j < 4 and k < 4:
                        o8_h4[(i, j, k)] = mpmath.mpf(v)
                    else:
                        o8_comp[(i, j, k)] = mpmath.mpf(v)

        # Test 1B: N=4, H4 split into C2 (4 edges) and complement (12 edges)
        h4_c2, h4_comp = {}, {}
        for i in range(4):
            for j in range(4):
                for k in range(4):
                    v = H4[i][j][k]
                    if v == 0:
                        continue
                    if i < 2 and j < 2 and k < 2:
                        h4_c2[(i, j, k)] = mpmath.mpf(v)
                    else:
                        h4_comp[(i, j, k)] = mpmath.mpf(v)

        # Test 2: N=64, H = (O8/8) x M8_unit with outer O8 split into H4 + comp
        h64_h4, h64_comp = {}, {}
        inv8 = mpmath.mpf(1) / 8
        for (i1, j1, k1), vo in o8_h4.items():
            for (i2, j2, k2), vm in m8_unit.items():
                h64_h4[(i1 * 8 + i2, j1 * 8 + j2, k1 * 8 + k2)] = (vo * inv8) * vm
        for (i1, j1, k1), vo in o8_comp.items():
            for (i2, j2, k2), vm in m8_unit.items():
                h64_comp[(i1 * 8 + i2, j1 * 8 + j2, k1 * 8 + k2)] = (vo * inv8) * vm

    deltas_n8 = [0.0, 0.1, 0.5, 1.0, 2.0, 5.0, 15.0, 30.0, 45.0, 60.0, 90.0, 120.0, 150.0, 180.0]
    deltas_n64 = [0.0, 0.1, 1.0, 5.0, 15.0, 30.0, 45.0, 60.0, 90.0, 180.0]

    sw_1a = run_split_phase_sweep("Test1A_N8_O8_H4_comp", 8, o8_h4, o8_comp, deltas_n8, steps=10, prec=512)
    an_1a = analyze_sweep("Test1A: N=8 O8 = H4(16) + e^{i*delta}*comp(48)", sw_1a, 0.1, 10, log)

    sw_1b = run_split_phase_sweep("Test1B_N4_H4_C2_comp", 4, h4_c2, h4_comp, deltas_n8, steps=10, prec=512)
    an_1b = analyze_sweep("Test1B: N=4 H4 = C2(4) + e^{i*delta}*comp(12)", sw_1b, 0.1, 10, log)

    sw_2 = run_split_phase_sweep("Test2_N64_H_O8split", 64, h64_h4, h64_comp, deltas_n64, steps=10, prec=512)
    an_2 = analyze_sweep("Test2: N=64 H = (H4 + e^{i*delta}*comp)/8 x M8", sw_2, 0.1, 10, log)

    # Check Test 1A full delta profile at tau=1, 2, 3, 4
    log("\n=== Test 1A: Relative Log2 Amplitude L(tau; delta) - L(tau; 0) across delta ===")
    log("deg    | tau=1        tau=2         tau=3          tau=4")
    for deg in deltas_n8:
        kd = f"{deg:.4f}"
        vals = [sw_1a[kd]["log2_norms"][str(t)] - sw_1a[f"{0.0:.4f}"]["log2_norms"][str(t)] for t in (1, 2, 3, 4)]
        log("%6.1f | %+10.4f  %+11.4f  %+12.4f  %+13.4f" % (deg, vals[0], vals[1], vals[2], vals[3]))

    elapsed = round(time.time() - t0, 3)
    log(f"\nElapsed: {elapsed}s")

    summary = {
        "generated_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "elapsed_sec": elapsed,
        "Test1A_analysis": an_1a,
        "Test1B_analysis": an_1b,
        "Test2_analysis": an_2,
        "Test1A_raw": sw_1a,
        "Test1B_raw": sw_1b,
        "Test2_raw": sw_2,
    }
    with open(os.path.join(OUT_DIR, "summary.json"), "w", encoding="utf-8") as f:
        json.dump(summary, f, indent=2, ensure_ascii=False)
    with open(os.path.join(OUT_DIR, "report.txt"), "w", encoding="utf-8") as f:
        f.write("\n".join(lines) + "\n")
    print(f"Saved -> {OUT_DIR}", flush=True)


if __name__ == "__main__":
    main()
