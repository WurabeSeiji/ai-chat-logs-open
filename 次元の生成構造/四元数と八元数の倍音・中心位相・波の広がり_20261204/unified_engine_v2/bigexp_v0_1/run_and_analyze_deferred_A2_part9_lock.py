#!/usr/bin/env python3
"""
Deferred Additional Experiment A2: Part 9
  Part 1: 10D Exact Closure (O_8 + 8_gluon_T3) Farey / Arnold Tongue Windows
          in 256-bit & 512-bit mpmath (tau = 2,000) across representative kappa values:
          0.6240 (p=24), 0.6340 (left of p=25), 0.6395 (p=25), 0.6440 (right of p=25),
          0.7605 (p=2), 0.8000 (quasi), 0.8500.
  Part 2: 64D SITE Lock vs Global (No-SITE) Lyapunov Divergence Test
          Compares tangent separation growth rate (lambda) under 1e-12 perturbation
          for [64D-1] deloc, [64D-2] loc, and [64D-3] cryst at kappa in {0.625, 0.6395, 0.7605, 0.8000}
          with SITE lock ON vs OFF (global), plus 256/512-bit bigexp_v0_1 check for global mode.
"""

from __future__ import annotations
import json
import math
import os
import sys
import time
from fractions import Fraction
import mpmath
import numpy as np

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
REF_DIR = "/Users/kiharahanakira/GitHub/ai-chat-logs-open/次元の生成構造/三次元正方配列の積と自己無撞着_20261127"

sys.path.insert(0, SCRIPT_DIR)
sys.path.insert(0, REF_DIR)

from bm_product_algebra_tables_v0 import make_mult_table
from tri_loop_large_crystal_v0 import tensor_prod_3d
from tri_loop_part5_multishell_gravity_v0 import build_closure, build_structure_tensor
from tri_loop_part8_su3_confinement_v0 import build_su3_algebra, casimir_op, build_color_probes
from tri_loop_part8_kappa_lock_test_v0 import norm_site_64, step_kappa_64

OUT_BASE = os.path.join(SCRIPT_DIR, "runs", "deferred_A2_part9_lock")


def detect_period_and_freq(series: np.ndarray, max_p: int = 64, tol: float = 1e-5):
    n = len(series)
    amp = float(np.max(series) - np.min(series))
    if amp < 1e-10:
        return 1, 0.0, "0/1", amp
    p_found = 0
    for p in range(1, max_p + 1):
        if float(np.max(np.abs(series[-p:] - series[-2 * p : -p]))) < tol * max(amp, 1.0):
            p_found = p
            break
    s0 = series - np.mean(series)
    spec = np.abs(np.fft.rfft(s0))
    spec[0] = 0.0
    k_peak = int(np.argmax(spec))
    freq = k_peak / float(n)
    frac = Fraction(freq).limit_denominator(32)
    return p_found, freq, f"{frac.numerator}/{frac.denominator}", amp


def run_part1_10d_closure():
    O8 = np.array(make_mult_table(8), dtype=np.float64)
    O8n = O8 / np.linalg.norm(O8)
    _, su3_T, pairs = build_su3_algebra(O8)
    probes, _, _ = build_color_probes(O8, pairs)
    P_in = probes["8_gluon_T3"]

    b_in = build_closure([O8n, P_in], max_dim=20)
    G_in = build_structure_tensor(b_in)
    r = len(b_in)
    c_vac = np.array([float(np.sum(O8n * b)) for b in b_in]); c_vac /= np.linalg.norm(c_vac)
    c_pr = np.array([float(np.sum(P_in * b)) for b in b_in]); c_pr /= np.linalg.norm(c_pr)

    # Extract nonzero terms of G_in[a, b, c, d]
    nz_G = []
    for a in range(r):
        for b in range(r):
            for c in range(r):
                for d in range(r):
                    v = float(G_in[a, b, c, d])
                    if abs(v) > 1e-13:
                        nz_G.append((a, b, c, d, v))
    print(f"[A2-P1] 10D closure r={r}, nonzero G_in terms={len(nz_G)}", flush=True)

    kappas = [
        ("0.6240", "p=24 window"),
        ("0.6340", "left of p=25"),
        ("0.6395", "p=25 window"),
        ("0.6440", "right of p=25"),
        ("0.7605", "p=2 window"),
        ("0.8000", "quasi band"),
        ("0.8500", "high kappa"),
    ]
    n_steps = 2000
    rec_last = 512
    results = []

    for ks, tag in kappas:
        rec = {"kappa": ks, "tag": tag, "steps": n_steps, "runs": {}}
        end_vecs = {}
        for prec in (256, 512):
            with mpmath.workprec(prec):
                G_mp = [(a, b, c, d, mpmath.mpf(repr(v))) for a, b, c, d, v in nz_G]
                cv = [mpmath.mpf(repr(float(x))) for x in c_vac]
                cp = [mpmath.mpf(repr(float(x))) for x in c_pr]
                eps = mpmath.mpf("0.05")
                C = [cv[i] + eps * cp[i] for i in range(r)]
                nC = mpmath.sqrt(sum(x * x for x in C))
                C = [x / nC for x in C]
                kap = mpmath.mpf(ks)
                omk = mpmath.mpf(1) - kap
                rec_c0 = []
                rec_nP = []
                rec_start = n_steps - rec_last
                for st in range(n_steps):
                    P = [mpmath.mpf(0)] * r
                    for a, b, c, d, val in G_mp:
                        P[d] += val * C[a] * C[b] * C[c]
                    nP = mpmath.sqrt(sum(x * x for x in P))
                    inv_nP = mpmath.mpf(1) / nP
                    Cn = [omk * C[i] + kap * P[i] * inv_nP for i in range(r)]
                    nCn = mpmath.sqrt(sum(x * x for x in Cn))
                    inv_nCn = mpmath.mpf(1) / nCn
                    C = [x * inv_nCn for x in Cn]
                    if st >= rec_start:
                        rec_c0.append(float(C[0]))
                        rec_nP.append(float(nP))
                p_c0, freq_c0, fstr_c0, amp_c0 = detect_period_and_freq(np.array(rec_c0))
                p_nP, freq_nP, fstr_nP, amp_nP = detect_period_and_freq(np.array(rec_nP))
                end_vecs[prec] = [mpmath.nstr(x, 60) for x in C]
                rec["runs"][str(prec)] = {
                    "p_c0": p_c0,
                    "freq_c0": fstr_c0,
                    "amp_c0": amp_c0,
                    "p_nP": p_nP,
                    "freq_nP": fstr_nP,
                    "nP_mean": float(np.mean(rec_nP)),
                }
        # Compare 256 vs 512 end vectors
        with mpmath.workprec(320):
            v2 = [mpmath.mpf(s) for s in end_vecs[256]]
            v5 = [mpmath.mpf(s) for s in end_vecs[512]]
            d25 = mpmath.sqrt(sum((a - b) ** 2 for a, b in zip(v2, v5)))
            rec["dist_256_512"] = mpmath.nstr(d25, 8)
        results.append(rec)
        r2, r5 = rec["runs"]["256"], rec["runs"]["512"]
        print(
            f"[A2-P1] k={ks} ({tag:13s}) | 256: p_c0={r2['p_c0']:2d} ({r2['freq_c0']:>5s}) | "
            f"512: p_c0={r5['p_c0']:2d} ({r5['freq_c0']:>5s}) | d(256,512)={rec['dist_256_512']}",
            flush=True,
        )
    return results


def measure_lyapunov_64d(U0: np.ndarray, kappa: float, mode: str, n_steps: int = 80):
    """Benettin finite-time Lyapunov exponent (re-orthonormalized every step at delta=1e-9)."""
    delta = 1e-9
    # Deterministic tangent direction
    rng_dir = np.zeros_like(U0)
    rng_dir[0, 1, 2] = 1.0
    rng_dir[3, 4, 5] = -0.7
    rng_dir /= np.linalg.norm(rng_dir)

    U = U0.copy()
    Up = U0 + delta * rng_dir
    if mode == "site":
        Up = norm_site_64(Up)
    else:
        Up /= np.linalg.norm(Up)
    d0 = float(np.linalg.norm(Up - U))
    if d0 < 1e-15:
        return 0.0, 0.0

    log_sum = 0.0
    valid_steps = 0
    for st in range(n_steps):
        U, _ = step_kappa_64(U, kappa, mode=mode)
        Up, _ = step_kappa_64(Up, kappa, mode=mode)
        diff = Up - U
        d1 = float(np.linalg.norm(diff))
        if d1 > 1e-15 and d0 > 1e-15:
            log_sum += math.log(d1 / d0)
            valid_steps += 1
            Up = U + (delta / d1) * diff
            if mode == "site":
                Up = norm_site_64(Up)
            else:
                Up /= np.linalg.norm(Up)
            d0 = float(np.linalg.norm(Up - U))
        else:
            break
    lam = log_sum / max(valid_steps, 1)
    return round(lam, 5), valid_steps


def run_part2_64d_site_lyap():
    O8 = np.array(make_mult_table(8), dtype=np.float64)
    O8n = O8 / np.linalg.norm(O8)
    D0 = np.zeros((8, 8, 8), dtype=np.float64); D0[0, 0, 0] = 1.0
    H64 = tensor_prod_3d(O8n, O8n)
    _, su3_T, pairs = build_su3_algebra(O8)
    probes, _, _ = build_color_probes(O8, pairs)
    P_glu = probes["8_gluon_T3"]

    U_deloc = norm_site_64(H64 + 0.05 * tensor_prod_3d(O8n, P_glu))
    U_loc = norm_site_64(H64 + 0.05 * tensor_prod_3d(D0, P_glu))
    U_cryst = H64.copy(); U_cryst[0, 1, 0] += 1e-4; U_cryst = norm_site_64(U_cryst)

    cases = [
        ("deloc", U_deloc),
        ("loc", U_loc),
        ("cryst", U_cryst),
    ]
    kappas = [0.6250, 0.6395, 0.7605, 0.8000]
    results = []
    for name, U0 in cases:
        for kap in kappas:
            lam_glob, st_g = measure_lyapunov_64d(U0, kap, mode="global", n_steps=80)
            lam_site, st_s = measure_lyapunov_64d(U0, kap, mode="site", n_steps=80)
            rec = {
                "case": name,
                "kappa": kap,
                "lambda_global": lam_glob,
                "steps_global": st_g,
                "lambda_site": lam_site,
                "steps_site": st_s,
            }
            results.append(rec)
            print(
                f"[A2-P2] 64D {name:5s} k={kap:.4f} | lambda_global={lam_glob:+.5f} ({st_g}st) | "
                f"lambda_site={lam_site:+.5f} ({st_s}st)",
                flush=True,
            )
    return results


def main():
    os.makedirs(OUT_BASE, exist_ok=True)
    t0 = time.time()
    p1 = run_part1_10d_closure()
    p2 = run_part2_64d_site_lyap()
    summary = {
        "elapsed_sec": round(time.time() - t0, 2),
        "part1_10d_closure": p1,
        "part2_64d_site_lyapunov": p2,
    }
    with open(os.path.join(OUT_BASE, "summary_A2_part9_lock.json"), "w", encoding="utf-8") as f:
        json.dump(summary, f, indent=2, ensure_ascii=False)
    print(f"Done A2 in {summary['elapsed_sec']}s.")


if __name__ == "__main__":
    main()
