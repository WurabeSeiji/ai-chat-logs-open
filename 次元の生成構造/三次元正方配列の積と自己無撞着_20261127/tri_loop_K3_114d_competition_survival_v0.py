#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Single-Question Audit (Main-Goal A Cut):
  Question: When combining Rapid Report J's 114D space (su(5) + 3(5+5bar) + 3(10+10bar) [+ T_yuk])
  with Rapid Report I's exact K=3 multi-shell coupling (O_8^{otimes 3} x internal closure,
  standard G_kappa normalization only), does the amplitude of the losing sector (10)
  survive at a finite nonzero value, or does it still decay to 0?

Rules strictly observed:
  - Zero random numbers.
  - Zero new normalizations (exact Rapid Report I tri_K3 + standard G_kappa only).
  - Saves script, CSV data (results/tri_loop_K3_114d_competition_survival_v0.csv), and log.

Usage: /usr/bin/python3 tri_loop_K3_114d_competition_survival_v0.py
"""
import csv
import math
import pathlib
import time
import numpy as np

from bm_product_algebra_tables_v0 import make_mult_table
from hexagon_exp6_54d_kappa_v0 import sandwich
from tri_loop_o8_multishell_dynamics_v0 import sandwich_8d
from tri_loop_114d_su5_5_10_yukawa_map_v0 import (
    build_su5_reps,
    build_114_basis,
    build_5_10_10_tensor,
)

HERE = pathlib.Path(__file__).resolve().parent
OUT_TXT = HERE / "results" / "tri_loop_K3_114d_competition_survival_v0.txt"
OUT_CSV = HERE / "results" / "tri_loop_K3_114d_competition_survival_v0.csv"
lines = []


def log(s=""):
    print(s, flush=True)
    lines.append(str(s))


def close_internal_basis(seed_tensors, max_iter=3, max_dim=12):
    """Exact Gram-Schmidt sandwich closure identical to Verification T (tri_loop_K3_exact_survival_window_v0.py)."""
    basis = [T / float(np.linalg.norm(T)) for T in seed_tensors]
    for _ in range(max_iter):
        d_cur = len(basis)
        added = 0
        for al in range(d_cur):
            for be in range(d_cur):
                for ga in range(al, d_cur):
                    S1 = sandwich(basis[al], basis[be], basis[ga])
                    S = S1 if al == ga else 0.5 * (S1 + sandwich(basis[ga], basis[be], basis[al]))
                    R = S.copy()
                    for b in basis:
                        R = R - float(np.vdot(R, b)) * b
                    nR, nS = float(np.linalg.norm(R)), float(np.linalg.norm(S))
                    if nS > 1e-13 and nR / nS > 1e-10:
                        for b in basis:
                            R = R - float(np.vdot(R, b)) * b
                        basis.append(R / float(np.linalg.norm(R)))
                        added += 1
                        if len(basis) >= max_dim:
                            break
                if len(basis) >= max_dim:
                    break
            if len(basis) >= max_dim:
                break
        if added == 0 or len(basis) >= max_dim:
            break

    d_int = len(basis)
    D_ex = np.zeros((d_int, d_int, d_int, d_int), dtype=np.float64)
    max_leak = 0.0
    for al in range(d_int):
        for be in range(d_int):
            for ga in range(al, d_int):
                S1 = sandwich(basis[al], basis[be], basis[ga])
                S = S1 if al == ga else 0.5 * (S1 + sandwich(basis[ga], basis[be], basis[al]))
                coeffs = np.array([float(np.vdot(S, basis[de])) for de in range(d_int)])
                D_ex[al, be, ga, :] = coeffs
                D_ex[ga, be, al, :] = coeffs
                nS = float(np.linalg.norm(S))
                if nS > 1e-13:
                    proj = sum(coeffs[de] * basis[de] for de in range(d_int))
                    leak = float(np.linalg.norm(S - proj)) / nS
                    if leak > max_leak:
                        max_leak = leak
    return basis, D_ex, max_leak


def main():
    t0 = time.time()
    log("=" * 98)
    log("Main-Goal A Single-Question Cut: O_8^{otimes 3} (K=3) x 114D (5 + 10 [+ T_yuk]) Loser Survival")
    log("=" * 98)

    # 1. Exact external M4 from Rapid Report I (Verification T)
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
            S = sandwich_8d(E4[a], E4[b], E4[a])
            M4[a, b] = float(np.vdot(S, E4[b]))

    u_ext1 = np.array([1.0, math.sqrt(3.0), 1.0, math.sqrt(3.0)]) / math.sqrt(8.0)
    u3 = np.einsum("i,j,k->ijk", u_ext1, u_ext1, u_ext1)
    eR3 = np.zeros((4, 4, 4)); eR3[2, 2, 2] = 1.0
    eQ3 = np.zeros((4, 4, 4)); eQ3[3, 3, 3] = 1.0
    u3_pert = u3 + 1e-3 * (eR3 + eQ3)
    u3_pert = u3_pert / float(np.linalg.norm(u3_pert))

    # 2. Build 114D seeds: B_f (su5), B_5 (3-gen equal 5+5bar), B_10 (3-gen equal 10+10bar), T_yuk (5-10-10)
    gens5, f5, R10, R20, pairs5 = build_su5_reps()
    make_T = build_114_basis(f5, R10, R20)
    I3 = np.eye(3, dtype=complex)
    Z3 = np.zeros((3, 3), dtype=complex)
    B_f  = make_T(1.0, Z3, Z3)
    B_5  = make_T(0.0, I3, Z3)
    B_10 = make_T(0.0, Z3, I3)

    B51010 = build_5_10_10_tensor(pairs5)
    T_yuk = np.zeros((114, 114, 114))
    eps3 = [(0, 1, 2, 1.0), (1, 2, 0, 1.0), (2, 0, 1, 1.0),
            (0, 2, 1, -1.0), (2, 1, 0, -1.0), (1, 0, 2, -1.0)]
    for c, d, e, sgn in eps3:
        o5, o10d, o10e = 24 + 10 * c, 54 + 20 * d, 54 + 20 * e
        T_yuk[o5:o5 + 10, o10d:o10d + 20, o10e:o10e + 20] += sgn * B51010
        T_yuk[o10d:o10d + 20, o10e:o10e + 20, o5:o5 + 10] += sgn * B51010.transpose(1, 2, 0)
        T_yuk[o10e:o10e + 20, o5:o5 + 10, o10d:o10d + 20] += sgn * B51010.transpose(2, 0, 1)

    log("\n[1] Building exact sandwich closure of 114D (B_f, B_5, B_10) [Model A] and (+ T_yuk) [Model B]...")
    basis_A, D_A, leak_A = close_internal_basis([B_f, B_5, B_10], max_iter=3, max_dim=12)
    log(f"    Model A (B_f, B_5, B_10): closed dim = {len(basis_A)}, max sandwich leak = {leak_A:.3e}")

    basis_B, D_B, leak_B = close_internal_basis([B_f, B_5, B_10, T_yuk], max_iter=3, max_dim=12)
    log(f"    Model B (B_f, B_5, B_10, T_yuk): closed dim = {len(basis_B)}, max sandwich leak = {leak_B:.3e}")

    def make_tri_K3(D_ex):
        d_int = D_ex.shape[0]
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
            Q = np.einsum("abgd,agi->bdi", D_ex, P_flat)
            return np.einsum("ib,bdi->id", X_flat, Q).reshape(4, 4, 4, d_int)
        return tri_K3

    def make_tri_K0(D_ex):
        def tri_K0(u):
            # Single-layer internal Tri(u)_d = sum_{a,b,g} D_ex[a,b,g,d] u_a u_b u_g
            return np.einsum("abgd,a,b,g->d", D_ex, u, u, u)
        return tri_K0

    tri_K3_A = make_tri_K3(D_A)
    tri_K0_A = make_tri_K0(D_A)
    tri_K3_B = make_tri_K3(D_B)
    tri_K0_B = make_tri_K0(D_B)

    csv_rows = []
    kappas = [0.20, 0.4832, 0.6350, 0.6408, 0.6450, 0.6500, 0.6550]
    N_STEPS = 400

    # =========================================================================
    # TEST 1: Model A (h = 0) — Equal-norm initial (a < 0, y5 = y10 > 0)
    # =========================================================================
    log("\n[2] TEST 1: Model A (B_f, B_5, B_10) — Single-layer (K=0) vs. Multi-shell (K=3), n=400 steps:")
    # Orthonormal basis coords: 0=B_f, 1=B_5, 2=B_10, (3..=closure extras)
    u0_A = np.zeros(len(basis_A))
    u0_A[0] = -0.40  # gauge a < 0
    u0_A[1] = +0.65  # 5 sector
    u0_A[2] = +0.65  # 10 sector (equal initial norm!)
    u0_A /= float(np.linalg.norm(u0_A))
    X0_A = np.multiply.outer(u3_pert, u0_A)
    X0_A /= float(np.linalg.norm(X0_A))

    log(f"    {'kappa':>7} | {'K=0 ||a||':>9} {'||5||':>9} {'||10||':>10} | {'K=3 ||a||':>9} {'||5||':>9} {'||10||':>10} {'||ext||':>9} | {'K=3 |Q|/|R|':>11}")
    for kap in kappas:
        # K=0 run
        u = u0_A.copy()
        for _ in range(N_STEPS):
            tu = tri_K0_A(u)
            ntu = float(np.linalg.norm(tu))
            u = (1.0 - kap) * u + kap * (tu / ntu)
            u /= float(np.linalg.norm(u))
        n0_a, n0_5, n0_10 = abs(u[0]), abs(u[1]), abs(u[2])

        # K=3 run
        X = X0_A.copy()
        for _ in range(N_STEPS):
            tX = tri_K3_A(X)
            ntX = float(np.linalg.norm(tX))
            X = (1.0 - kap) * X + kap * (tX / ntX)
            X /= float(np.linalg.norm(X))
        n3_a  = float(np.linalg.norm(X[..., 0]))
        n3_5  = float(np.linalg.norm(X[..., 1]))
        n3_10 = float(np.linalg.norm(X[..., 2]))
        n3_ex = float(np.linalg.norm(X[..., 3:])) if len(basis_A) > 3 else 0.0
        nR = float(np.linalg.norm(X[2, 2, 2, :]))
        nQ = float(np.linalg.norm(X[3, 3, 3, :]))
        qr = nQ / (nR + 1e-300)
        log(f"    {kap:7.4f} | {n0_a:9.4f} {n0_5:9.4f} {n0_10:10.3e} | {n3_a:9.4f} {n3_5:9.4f} {n3_10:10.3e} {n3_ex:9.3e} | {qr:11.5f}")
        csv_rows.append({
            "model": "A_h0", "kappa": kap, "n_steps": N_STEPS,
            "K0_a": n0_a, "K0_5": n0_5, "K0_10": n0_10, "K0_h": 0.0,
            "K3_a": n3_a, "K3_5": n3_5, "K3_10": n3_10, "K3_h": 0.0, "K3_extra": n3_ex, "K3_Q_over_R": qr,
        })

    # =========================================================================
    # TEST 2: Model B (h_0 != 0) — Equal-norm (5, 10) + Yukawa T_yuk
    # =========================================================================
    log("\n[3] TEST 2: Model B (B_f, B_5, B_10, T_yuk) — Single-layer (K=0) vs. Multi-shell (K=3), n=400 steps:")
    u0_B = np.zeros(len(basis_B))
    u0_B[0] = -0.35
    u0_B[1] = +0.60
    u0_B[2] = +0.60
    u0_B[3] = +0.35  # strong O(1) T_yuk seed!
    u0_B /= float(np.linalg.norm(u0_B))
    X0_B = np.multiply.outer(u3_pert, u0_B)
    X0_B /= float(np.linalg.norm(X0_B))

    log(f"    {'kappa':>7} | {'K=0 ||a||':>9} {'||5||':>9} {'||10||':>10} {'||h||':>10} | {'K=3 ||a||':>9} {'||5||':>9} {'||10||':>10} {'||h||':>10} {'||ext||':>9}")
    for kap in kappas:
        u = u0_B.copy()
        for _ in range(N_STEPS):
            tu = tri_K0_B(u)
            ntu = float(np.linalg.norm(tu))
            u = (1.0 - kap) * u + kap * (tu / ntu)
            u /= float(np.linalg.norm(u))
        n0_a, n0_5, n0_10, n0_h = abs(u[0]), abs(u[1]), abs(u[2]), abs(u[3])

        X = X0_B.copy()
        for _ in range(N_STEPS):
            tX = tri_K3_B(X)
            ntX = float(np.linalg.norm(tX))
            X = (1.0 - kap) * X + kap * (tX / ntX)
            X /= float(np.linalg.norm(X))
        n3_a  = float(np.linalg.norm(X[..., 0]))
        n3_5  = float(np.linalg.norm(X[..., 1]))
        n3_10 = float(np.linalg.norm(X[..., 2]))
        n3_h  = float(np.linalg.norm(X[..., 3]))
        n3_ex = float(np.linalg.norm(X[..., 4:])) if len(basis_B) > 4 else 0.0
        nR = float(np.linalg.norm(X[2, 2, 2, :]))
        nQ = float(np.linalg.norm(X[3, 3, 3, :]))
        qr = nQ / (nR + 1e-300)
        log(
            f"    {kap:7.4f} | {n0_a:9.4f} {n0_5:9.4f} {n0_10:10.3e} {n0_h:10.3e} | "
            f"{n3_a:9.4f} {n3_5:9.4f} {n3_10:10.3e} {n3_h:10.3e} {n3_ex:9.3e}"
        )
        csv_rows.append({
            "model": "B_h035", "kappa": kap, "n_steps": N_STEPS,
            "K0_a": n0_a, "K0_5": n0_5, "K0_10": n0_10, "K0_h": n0_h,
            "K3_a": n3_a, "K3_5": n3_5, "K3_10": n3_10, "K3_h": n3_h, "K3_extra": n3_ex, "K3_Q_over_R": qr,
        })

    # =========================================================================
    # TEST 3: Model A with 10-favored initial condition (||10|| = 0.85, ||5|| = 0.25)
    # =========================================================================
    log("\n[4] TEST 3: Model A with 10-favored initial condition (||a||=0.46, ||5||=0.25, ||10||=0.85), n=400:")
    u0_10 = np.zeros(len(basis_A))
    u0_10[0] = -0.46
    u0_10[1] = +0.25
    u0_10[2] = +0.85
    u0_10 /= float(np.linalg.norm(u0_10))
    X0_10 = np.multiply.outer(u3_pert, u0_10)
    X0_10 /= float(np.linalg.norm(X0_10))

    log(f"    {'kappa':>7} | {'K=0 ||a||':>9} {'||5||':>9} {'||10||':>10} | {'K=3 ||a||':>9} {'||5||':>9} {'||10||':>10} {'||ext||':>9}")
    for kap in kappas:
        u = u0_10.copy()
        for _ in range(N_STEPS):
            tu = tri_K0_A(u)
            ntu = float(np.linalg.norm(tu))
            u = (1.0 - kap) * u + kap * (tu / ntu)
            u /= float(np.linalg.norm(u))
        n0_a, n0_5, n0_10 = abs(u[0]), abs(u[1]), abs(u[2])

        X = X0_10.copy()
        for _ in range(N_STEPS):
            tX = tri_K3_A(X)
            ntX = float(np.linalg.norm(tX))
            X = (1.0 - kap) * X + kap * (tX / ntX)
            X /= float(np.linalg.norm(X))
        n3_a  = float(np.linalg.norm(X[..., 0]))
        n3_5  = float(np.linalg.norm(X[..., 1]))
        n3_10 = float(np.linalg.norm(X[..., 2]))
        n3_ex = float(np.linalg.norm(X[..., 3:])) if len(basis_A) > 3 else 0.0
        nR = float(np.linalg.norm(X[2, 2, 2, :]))
        nQ = float(np.linalg.norm(X[3, 3, 3, :]))
        qr = nQ / (nR + 1e-300)
        log(f"    {kap:7.4f} | {n0_a:9.4f} {n0_5:9.4f} {n0_10:10.3e} | {n3_a:9.4f} {n3_5:9.4f} {n3_10:10.3e} {n3_ex:9.3e}")
        csv_rows.append({
            "model": "A_10fav", "kappa": kap, "n_steps": N_STEPS,
            "K0_a": n0_a, "K0_5": n0_5, "K0_10": n0_10, "K0_h": 0.0,
            "K3_a": n3_a, "K3_5": n3_5, "K3_10": n3_10, "K3_h": 0.0, "K3_extra": n3_ex, "K3_Q_over_R": qr,
        })

    with OUT_CSV.open("w", newline="", encoding="utf-8") as fp:
        w = csv.DictWriter(fp, fieldnames=list(csv_rows[0].keys()))
        w.writeheader()
        w.writerows(csv_rows)

    log(f"\nSaved CSV: {OUT_CSV.name} ({len(csv_rows)} rows)")
    log(f"Elapsed: {time.time() - t0:.2f} s")
    OUT_TXT.write_text("\n".join(lines) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
