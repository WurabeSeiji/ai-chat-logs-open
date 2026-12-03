#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Long-Term Sweep Audit for kappa in [0.60, 0.68] (114D K=0 Model A/B & K=3 Model A TEST 3):
Determines whether the multi-component finite amplitudes observed at n=400 in
tri_loop_K3_114d_competition_survival_v0.txt are:
  (a) true long-term attractors / periodic / chaotic bounded coexistence, or
  (b) slow transient drift decaying to 0 (or collapsing to pure gauge).

Zero random numbers, zero new normalizations.
Saves:
  results/tri_loop_114d_kappa064_longterm_sweep_v0.txt
  results/tri_loop_114d_kappa064_longterm_sweep_v0.csv

Usage: /usr/bin/python3 tri_loop_114d_kappa064_longterm_sweep_v0.py
"""
import csv
import math
import pathlib
import time
import numpy as np

from bm_product_algebra_tables_v0 import make_mult_table
from hexagon_exp6_54d_kappa_v0 import sandwich
from tri_loop_o8_multishell_dynamics_v0 import sandwich_8d
from tri_loop_114d_su5_5_10_yukawa_map_v0 import build_su5_reps, build_114_basis

HERE = pathlib.Path(__file__).resolve().parent
OUT_TXT = HERE / "results" / "tri_loop_114d_kappa064_longterm_sweep_v0.txt"
OUT_CSV = HERE / "results" / "tri_loop_114d_kappa064_longterm_sweep_v0.csv"
lines = []


def log(s=""):
    print(s, flush=True)
    lines.append(str(s))


# Exact 114D 4-var map in orthonormal coordinates u = sqrt(norms4) * v (rel err 2.92e-16)
NORMS4 = np.array([120.0, 216.0, 648.0, 2160.0])
SQ4 = np.sqrt(NORMS4)


def tri_K0_4var_ortho(u):
    v = u / SQ4
    a, y5, y10, h = v
    vp = np.array([
        -2.5 * a**3 - 1.5 * y5**3 - 4.5 * y10**3,
        -2.5 * a * y5**2 + 0.1 * y5**3 - 12.0 * y10 * h**2,
        -2.5 * a * y10**2 - 4.0 * y5 * h**2 - 1.1 * y10**3 - 8.0 * y10 * h**2,
        -2.4 * y5 * y10 * h - 2.4 * y10**2 * h,
    ])
    return SQ4 * vp


def detect_period(hist, tol=1e-7):
    """Detect period P in 1..16 from tail of trajectory hist (shape: W x d)."""
    last = hist[-1]
    for p in range(1, 17):
        if len(hist) > 2 * p:
            if np.linalg.norm(last - hist[-1 - p]) < tol and np.linalg.norm(hist[-2] - hist[-2 - p]) < tol:
                return p
    return 0  # aperiodic / chaotic / still drifting


def run_K0_long(label, u0, kappas, n_max=100000, tail_w=200):
    rows = []
    log(f"\n--- {label} (K=0 exact 4-var, n_max={n_max}) ---")
    log(
        f"    {'kappa':>7} | {'n=400 (5,10,h)':>24} | {'n=10k (5,10,h)':>24} | "
        f"{'n=100k tail [min..max] ||5||':>22} {'||10||':>22} {'||h||':>22} | {'P':>2} | {'verdict'}"
    )
    for kap in kappas:
        u = u0.copy()
        u /= float(np.linalg.norm(u))
        snap400 = snap2k = snap10k = None
        tail = np.zeros((tail_w, 4))
        for n in range(1, n_max + 1):
            tu = tri_K0_4var_ortho(u)
            ntu = float(np.linalg.norm(tu))
            u = (1.0 - kap) * u + kap * (tu / ntu)
            u /= float(np.linalg.norm(u))
            if n == 400:
                snap400 = np.abs(u).copy()
            elif n == 2000:
                snap2k = np.abs(u).copy()
            elif n == 10000:
                snap10k = np.abs(u).copy()
            if n > n_max - tail_w:
                tail[n - (n_max - tail_w) - 1] = u

        abs_t = np.abs(tail)
        mins = abs_t.min(axis=0)
        maxs = abs_t.max(axis=0)
        P = detect_period(tail)
        # Classify verdict based on tail maxs at n=100,000
        alive5 = maxs[1] > 1e-4
        alive10 = maxs[2] > 1e-4
        aliveh = maxs[3] > 1e-4
        if alive5 and alive10 and aliveh:
            verdict = f"COEXIST_4(P={P})" if P > 0 else "COEXIST_4(aperiodic)"
        elif alive5 and alive10:
            verdict = f"COEXIST_5_10(P={P})" if P > 0 else "COEXIST_5_10(aperiodic)"
        elif alive5:
            verdict = f"ONLY_5(P={P})"
        elif alive10:
            verdict = f"ONLY_10(P={P})"
        else:
            verdict = f"PURE_GAUGE(P={P})"

        s400 = f"({snap400[1]:.3f},{snap400[2]:.3f},{snap400[3]:.3f})"
        s10k = f"({snap10k[1]:.3f},{snap10k[2]:.3f},{snap10k[3]:.3f})"
        r5 = f"[{mins[1]:.3e}..{maxs[1]:.3e}]"
        r10 = f"[{mins[2]:.3e}..{maxs[2]:.3e}]"
        rh = f"[{mins[3]:.3e}..{maxs[3]:.3e}]"
        log(f"    {kap:7.4f} | {s400:>24} | {s10k:>24} | {r5:>22} {r10:>22} {rh:>22} | {P:2d} | {verdict}")
        rows.append({
            "run": label, "kappa": kap, "n_max": n_max, "period": P, "verdict": verdict,
            "n400_5": snap400[1], "n400_10": snap400[2], "n400_h": snap400[3],
            "n2k_5": snap2k[1], "n2k_10": snap2k[2], "n2k_h": snap2k[3],
            "n10k_5": snap10k[1], "n10k_10": snap10k[2], "n10k_h": snap10k[3],
            "tail_min_5": mins[1], "tail_max_5": maxs[1],
            "tail_min_10": mins[2], "tail_max_10": maxs[2],
            "tail_min_h": mins[3], "tail_max_h": maxs[3],
        })
    return rows


def main():
    t0 = time.time()
    log("=" * 118)
    log("Long-Term Sweep Audit: 114D K=0 (n=100,000) & K=3 TEST 3 (n=10,000) in kappa in [0.60, 0.68]")
    log("=" * 118)

    all_rows = []
    kappas_K0 = [0.600, 0.610, 0.620, 0.630, 0.635, 0.640, 0.6408, 0.645, 0.650, 0.655, 0.660, 0.670, 0.680]

    # Part 1: K=0 long-term sweeps (exact same 3 initial conditions as tri_loop_K3_114d_competition_survival_v0.py)
    all_rows += run_K0_long("K0_TEST1_ModelA_equal", np.array([-0.40, 0.65, 0.65, 0.0]), kappas_K0, n_max=100000)
    all_rows += run_K0_long("K0_TEST2_ModelB_h035",  np.array([-0.35, 0.60, 0.60, 0.35]), kappas_K0, n_max=100000)
    all_rows += run_K0_long("K0_TEST3_ModelA_10fav", np.array([-0.46, 0.25, 0.85, 0.0]), kappas_K0, n_max=100000)

    # Part 2: K=3 TEST 3 (Model A 5D exact closure) long-term sweep (n = 10,000)
    log("\n--- Part 2: Building exact 5D sandwich closure for K=3 Model A TEST 3 (n_max=10,000) ---")
    O8_raw = np.array(make_mult_table(8), dtype=np.float64)
    groups = [[0], [1, 2, 3], [4], [5, 6, 7]]
    E4 = []
    for g in groups:
        P = np.zeros((8, 8, 8), dtype=np.float64)
        for j in g:
            P[:, j, :] = O8_raw[:, j, :]
        E4.append(P / np.linalg.norm(P))
    M4 = np.zeros((4, 4), dtype=np.float64)
    for a in range(4):
        for b in range(4):
            M4[a, b] = float(np.vdot(sandwich_8d(E4[a], E4[b], E4[a]), E4[b]))

    u_ext1 = np.array([1.0, math.sqrt(3.0), 1.0, math.sqrt(3.0)]) / math.sqrt(8.0)
    u3 = np.einsum("i,j,k->ijk", u_ext1, u_ext1, u_ext1)
    eR3 = np.zeros((4, 4, 4)); eR3[2, 2, 2] = 1.0
    eQ3 = np.zeros((4, 4, 4)); eQ3[3, 3, 3] = 1.0
    u3_pert = (u3 + 1e-3 * (eR3 + eQ3))
    u3_pert /= float(np.linalg.norm(u3_pert))

    gens5, f5, R10, R20, _ = build_su5_reps()
    make_T = build_114_basis(f5, R10, R20)
    I3, Z3 = np.eye(3, dtype=complex), np.zeros((3, 3), dtype=complex)
    basis = [T / float(np.linalg.norm(T)) for T in (make_T(1.0, Z3, Z3), make_T(0.0, I3, Z3), make_T(0.0, Z3, I3))]
    for _ in range(3):
        d_cur = len(basis)
        added = 0
        for al in range(d_cur):
            for be in range(d_cur):
                for ga in range(al, d_cur):
                    S1 = sandwich(basis[al], basis[be], basis[ga])
                    S = S1 if al == ga else 0.5 * (S1 + sandwich(basis[ga], basis[be], basis[al]))
                    R = S.copy()
                    for b in basis:
                        R -= float(np.vdot(R, b)) * b
                    nR, nS = float(np.linalg.norm(R)), float(np.linalg.norm(S))
                    if nS > 1e-13 and nR / nS > 1e-10:
                        for b in basis:
                            R -= float(np.vdot(R, b)) * b
                        basis.append(R / float(np.linalg.norm(R)))
                        added += 1
        if added == 0:
            break
    d_int = len(basis)
    assert d_int == 5
    D_A = np.zeros((d_int, d_int, d_int, d_int), dtype=np.float64)
    for al in range(d_int):
        for be in range(d_int):
            for ga in range(al, d_int):
                S1 = sandwich(basis[al], basis[be], basis[ga])
                S = S1 if al == ga else 0.5 * (S1 + sandwich(basis[ga], basis[be], basis[al]))
                coeffs = np.array([float(np.vdot(S, basis[de])) for de in range(d_int)])
                D_A[al, be, ga, :] = coeffs
                D_A[ga, be, al, :] = coeffs

    def tri_K3(X):
        P = np.zeros((d_int, d_int, 4, 4, 4), dtype=np.float64)
        for al in range(d_int):
            for ga in range(al, d_int):
                y = X[..., al] * X[..., ga]
                y = np.tensordot(y, M4, axes=([0], [0]))
                y = np.tensordot(y, M4, axes=([0], [0]))
                y = np.tensordot(y, M4, axes=([0], [0]))
                P[al, ga] = y
                P[ga, al] = y
        P_flat = P.reshape(d_int, d_int, 64)
        X_flat = X.reshape(64, d_int)
        Q = np.einsum("abgd,agi->bdi", D_A, P_flat)
        return np.einsum("ib,bdi->id", X_flat, Q).reshape(4, 4, 4, d_int)

    u0_10 = np.array([-0.46, 0.25, 0.85, 0.0, 0.0])
    u0_10 /= float(np.linalg.norm(u0_10))
    X0_10 = np.multiply.outer(u3_pert, u0_10)
    X0_10 /= float(np.linalg.norm(X0_10))

    kappas_K3 = [0.630, 0.635, 0.640, 0.6408, 0.645, 0.650]
    n_max3 = 10000
    tail_w3 = 200
    log(
        f"    {'kappa':>7} | {'n=400 (a,5,10,ext)':>28} | {'n=2k (a,5,10,ext)':>28} | "
        f"{'n=10k tail ||10|| [min..max]':>26} | {'||ext|| [min..max]':>24} | {'P':>2} | {'verdict'}"
    )
    for kap in kappas_K3:
        X = X0_10.copy()
        s400 = s2k = None
        tail_norms = np.zeros((tail_w3, 4))  # (||a||, ||5||, ||10||, ||ext||)
        tail_vecs = np.zeros((tail_w3, 64 * d_int))
        for n in range(1, n_max3 + 1):
            tX = tri_K3(X)
            ntX = float(np.linalg.norm(tX))
            X = (1.0 - kap) * X + kap * (tX / ntX)
            X /= float(np.linalg.norm(X))
            if n == 400:
                s400 = (
                    float(np.linalg.norm(X[..., 0])), float(np.linalg.norm(X[..., 1])),
                    float(np.linalg.norm(X[..., 2])), float(np.linalg.norm(X[..., 3:])),
                )
            elif n == 2000:
                s2k = (
                    float(np.linalg.norm(X[..., 0])), float(np.linalg.norm(X[..., 1])),
                    float(np.linalg.norm(X[..., 2])), float(np.linalg.norm(X[..., 3:])),
                )
            if n > n_max3 - tail_w3:
                idx = n - (n_max3 - tail_w3) - 1
                tail_norms[idx] = [
                    float(np.linalg.norm(X[..., 0])), float(np.linalg.norm(X[..., 1])),
                    float(np.linalg.norm(X[..., 2])), float(np.linalg.norm(X[..., 3:])),
                ]
                tail_vecs[idx] = X.ravel()

        mins = tail_norms.min(axis=0)
        maxs = tail_norms.max(axis=0)
        P = detect_period(tail_vecs, tol=1e-6)
        verdict = f"K3_ONLY_10(P={P})" if maxs[2] > 1e-4 else f"K3_PURE_GAUGE(P={P})"
        log(
            f"    {kap:7.4f} | ({s400[0]:.3f},{s400[1]:.3f},{s400[2]:.3f},{s400[3]:.3f}) | "
            f"({s2k[0]:.3f},{s2k[1]:.3f},{s2k[2]:.3f},{s2k[3]:.3f}) | "
            f"[{mins[2]:.3e}..{maxs[2]:.3e}] | [{mins[3]:.3e}..{maxs[3]:.3e}] | {P:2d} | {verdict}"
        )
        all_rows.append({
            "run": "K3_TEST3_ModelA_10fav", "kappa": kap, "n_max": n_max3, "period": P, "verdict": verdict,
            "n400_5": s400[1], "n400_10": s400[2], "n400_h": s400[3],
            "n2k_5": s2k[1], "n2k_10": s2k[2], "n2k_h": s2k[3],
            "n10k_5": tail_norms[-1, 1], "n10k_10": tail_norms[-1, 2], "n10k_h": tail_norms[-1, 3],
            "tail_min_5": mins[1], "tail_max_5": maxs[1],
            "tail_min_10": mins[2], "tail_max_10": maxs[2],
            "tail_min_h": mins[3], "tail_max_h": maxs[3],
        })

    with OUT_CSV.open("w", newline="", encoding="utf-8") as fp:
        w = csv.DictWriter(fp, fieldnames=list(all_rows[0].keys()))
        w.writeheader()
        w.writerows(all_rows)

    log(f"\nSaved CSV: {OUT_CSV.name} ({len(all_rows)} rows)")
    log(f"Elapsed: {time.time() - t0:.2f} s")
    OUT_TXT.write_text("\n".join(lines) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
