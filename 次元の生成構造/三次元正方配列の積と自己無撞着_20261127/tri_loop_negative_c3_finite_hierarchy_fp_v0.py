#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Verification Z3: Exact Finite Non-Zero Hierarchy Fixed Points (y_+, y_-, 0) & (y_+, y_-, y_-)
for Representations with 2*C2(R) > C2(adj) (c3 < 0):
  - SU(5) + 3*(10 + 10bar)  [C2(adj)=5, C2(10)=18/5, T(10)=3/2, c3=-11/10]
  - SO(10) + 3*(16 + 16bar) [C2(adj)=8, C2(16)=45/8, T(16)=2,   c3=-13/8]
  - Compare with SU(5) + 3*(5 + 5bar) [c3=+1/10 > 0: no 2-positive-root fixed point!]

Tests whether c3 < 0 creates a TRUE FINITE NON-ZERO MASS RATIO ATTRACTOR (internal determination
of stopping step n -> infinity without external cutoff!) and checks stability under G_kappa.
Zero random numbers.
Usage: /usr/bin/python3 tri_loop_negative_c3_finite_hierarchy_fp_v0.py
"""
import math
import pathlib
import time
import numpy as np
from scipy.optimize import root

HERE = pathlib.Path(__file__).resolve().parent
OUT = HERE / "results" / "tri_loop_negative_c3_finite_hierarchy_fp_v0.txt"
lines = []


def log(s=""):
    print(s, flush=True)
    lines.append(str(s))


def analyze_sector(name, C2_adj, C2_R, T_R, n_a, n_y):
    """
    Exact 3-generation diagonal map:
      a'   = -(1/2)*C2_adj * a^3 - T_R * sum(y_k^3)
      y_k' = -(1/2)*C2_adj * a * y_k^2 + c3 * y_k^3
    where c3 = (1/2)*(C2_adj - 2*C2_R).
    Norm: ||T||^2 = n_a * a^2 + n_y * sum(y_k^2).
    """
    c_a = -0.5 * C2_adj
    c3 = 0.5 * (C2_adj - 2.0 * C2_R)
    log(f"\n{'='*90}")
    log(f"Sector: {name} | C2(adj)={C2_adj}, C2(R)={C2_R}, T(R)={T_R}, c3={c3:+.6f}")
    log(f"{'='*90}")

    def map_tri(x):
        a, y1, y2, y3 = x
        ap = c_a * (a ** 3) - T_R * (y1 ** 3 + y2 ** 3 + y3 ** 3)
        y1p = c_a * a * (y1 ** 2) + c3 * (y1 ** 3)
        y2p = c_a * a * (y2 ** 2) + c3 * (y2 ** 3)
        y3p = c_a * a * (y3 ** 2) + c3 * (y3 ** 3)
        return np.array([ap, y1p, y2p, y3p])

    w = np.array([n_a, n_y, n_y, n_y], dtype=float)
    sqw = np.sqrt(w)

    def norm_x(x):
        return math.sqrt(float(np.sum(w * (x ** 2))))

    # Search for fixed points with a < 0, y1 >= y2 >= y3 >= 0, lam > 0
    # Patterns to test:
    #   (1,1,1) degenerate
    #   (+,+,0) 2-gen equal
    #   (+,0,0) 1-gen rank-1
    #   (+, -, 0) 2-root finite ratio (y1 > y2 > 0, y3 = 0)
    #   (+, +, -) 2-root (y1 = y2 > y3 > 0)
    #   (+, -, -) 2-root (y1 > y2 = y3 > 0)
    seeds = [
        ("3-deg (y,y,y)",   [-0.4, 0.5, 0.5, 0.5]),
        ("2-deg (y,y,0)",   [-0.4, 0.6, 0.6, 0.0]),
        ("1-gen (y,0,0)",   [-0.4, 0.8, 0.0, 0.0]),
        ("2-root (y+,y-,0)",[-0.4, 0.7, 0.2, 0.0]),
        ("2-root (y+,y-,0)b",[-0.4, 0.8, 0.05, 0.0]),
        ("2-root (y+,y+,y-)",[-0.4, 0.6, 0.6, 0.15]),
        ("2-root (y+,y-,y-)",[-0.4, 0.7, 0.15, 0.15]),
        ("2-root (y+,y-,y-)b",[-0.4, 0.8, 0.05, 0.05]),
    ]

    fps = []
    for label, s0 in seeds:
        x0 = np.array(s0, dtype=float)
        x0 /= norm_x(x0)
        lam0 = float(np.sum(w * map_tri(x0) * x0))

        def res_fn(z):
            x = z[:4]
            lam = z[4]
            r = np.zeros(5)
            r[:4] = map_tri(x) - lam * x
            r[4] = norm_x(x) ** 2 - 1.0
            return r

        sol = root(res_fn, np.append(x0, lam0), tol=1e-14)
        if not sol.success or np.linalg.norm(res_fn(sol.x)) > 1e-11:
            continue
        xf = sol.x[:4]
        lamf = float(sol.x[4])
        if lamf <= 1e-12:
            continue
        if xf[0] > 0:
            xf = -xf
        # Require y_k >= -1e-9 (positive generation branch)
        if np.min(xf[1:]) < -1e-7:
            continue
        xf[1:] = np.sort(np.maximum(xf[1:], 0.0))[::-1]
        # Deduplicate
        dup = False
        for px, pl, _ in fps:
            if np.linalg.norm(xf - px) < 1e-6:
                dup = True
                break
        if not dup:
            fps.append((xf, lamf, label))

    fps.sort(key=lambda t: -t[1])
    log(f"    Found {len(fps)} positive-lambda fixed points (a < 0, y1 >= y2 >= y3 >= 0):")
    log(f"    {'Pattern':>18s} | {'lambda':>11s} | {'y2/y1':>9s} | {'y3/y1':>9s} | {'a':>8s} | {'y1,y2,y3':>26s} | {'tan eigs of F_+'}")
    for xf, lamf, label in fps:
        # Exact Jacobian of map_tri
        a, y1, y2, y3 = xf
        J = np.zeros((4, 4))
        J[0, 0] = 3 * c_a * a * a
        J[0, 1] = -3 * T_R * y1 * y1
        J[0, 2] = -3 * T_R * y2 * y2
        J[0, 3] = -3 * T_R * y3 * y3
        for k, yk in enumerate((y1, y2, y3), 1):
            J[k, 0] = c_a * yk * yk
            J[k, k] = 2 * c_a * a * yk + 3 * c3 * yk * yk
        Ju = np.diag(sqw) @ J @ np.diag(1.0 / sqw)
        uf = sqw * xf
        P = np.eye(4) - np.outer(uf, uf)
        M = P @ (Ju / lamf) @ P
        eigs = np.linalg.eigvals(M)
        idx0 = np.argmin(np.abs(eigs))
        te = np.sort(np.delete(eigs, idx0).real)[::-1]
        r21 = y2 / y1 if y1 > 1e-12 else 0.0
        r31 = y3 / y1 if y1 > 1e-12 else 0.0
        # Stability condition for G_kappa: |1 - k + k*e| < 1 for all tangent eigs e
        # Requires all e < 1; then stable for 0 < k < 2 / (1 - min(e))
        stable = all(e < 1.0 - 1e-9 for e in te)
        k_max = 2.0 / (1.0 - min(te)) if stable else 0.0
        st_str = f"STABLE (k<{k_max:.3f})" if stable else f"UNSTABLE (max={te[0]:+.3f})"
        log(
            f"    {label:>18s} | {lamf:11.5e} | {r21:9.5f} | {r31:9.5f} | {a:+8.5f} | "
            f"({y1:.4f},{y2:.4f},{y3:.4f}) | [{', '.join(f'{e:+.3f}' for e in te)}] -> {st_str}"
        )

    # Also test direct G_kappa evolution from generic 3-gen initial perturbation (y1 > y2 > y3 > 0)
    log(f"\n    --- Direct G_kappa evolution test (kappa=0.15, generic initial y=(1.0, 0.7, 0.3)) ---")
    x = np.array([-0.5, 1.0, 0.7, 0.3], dtype=float)
    x /= norm_x(x)
    kappa = 0.15
    for n in range(1, 501):
        xp = map_tri(x)
        xp /= norm_x(xp)
        x = (1.0 - kappa) * x + kappa * xp
        x /= norm_x(x)
        if n in (1, 10, 50, 100, 200, 500):
            y = x[1:]
            log(f"      n={n:3d} | a={x[0]:+.5f} | y=({y[0]:.5f},{y[1]:.5f},{y[2]:.5f}) | y2/y1={y[1]/y[0]:.6e} | y3/y1={y[2]/y[0]:.6e}")

    # Test starting near 2-root (y+, y-, 0) if one exists, or from small perturbation around degenerate
    log(f"    --- Direct G_kappa evolution test (kappa=0.15, near-degenerate eps=1e-3, phi=0.32pi) ---")
    eps = 1e-3
    phi = 0.32 * math.pi
    z3 = np.sort([1.0 + eps * math.cos(2 * math.pi * k / 3.0 + phi) for k in range(3)])[::-1]
    x = np.array([-0.5, z3[0], z3[1], z3[2]], dtype=float)
    x /= norm_x(x)
    for n in range(1, 501):
        xp = map_tri(x)
        xp /= norm_x(xp)
        x = (1.0 - kappa) * x + kappa * xp
        x /= norm_x(x)
        if n in (1, 20, 50, 100, 200, 500):
            y = x[1:]
            log(f"      n={n:3d} | a={x[0]:+.5f} | y=({y[0]:.5f},{y[1]:.5f},{y[2]:.5f}) | y2/y1={y[1]/y[0]:.6e} | y3/y1={y[2]/y[0]:.6e}")


def main():
    t0 = time.time()
    log("=" * 90)
    log("Verification Z3: Finite Non-Zero Hierarchy Fixed Points for c3 < 0 Representations")
    log("=" * 90)

    # 1. SU(5) fund 5 (c3 = +1/10 > 0, baseline)
    analyze_sector("SU(5) + 3*(5+5bar)", C2_adj=5.0, C2_R=2.4, T_R=0.5, n_a=120.0, n_y=72.0)

    # 2. SU(5) asym 10 (c3 = -11/10 < 0)
    analyze_sector("SU(5) + 3*(10+10bar)", C2_adj=5.0, C2_R=3.6, T_R=1.5, n_a=120.0, n_y=216.0)

    # 3. SO(10) spinor 16 (c3 = -13/8 < 0)
    # Norm weights: ||f_so10||^2 = 45 * C2_adj = 45 * 8 = 360.
    # For each copy of 16+16bar: 3*2 * 45 * (2*T(16))?
    # Wait: in realified 32x32, sum_g ||R_g||_F^2 = 45 * (2 * K_R) = 45 * 4 = 180, times 3 slots = 540.
    analyze_sector("SO(10) + 3*(16+16bar)", C2_adj=8.0, C2_R=5.625, T_R=2.0, n_a=360.0, n_y=540.0)

    log(f"\nElapsed: {time.time() - t0:.2f} s")
    OUT.write_text("\n".join(lines) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
