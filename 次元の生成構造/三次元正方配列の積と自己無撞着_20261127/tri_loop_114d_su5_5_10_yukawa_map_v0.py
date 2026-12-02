#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Verification Z1: Exact 114D SU(5) + 3(5+5bar) + 3(10+10bar) matrix map,
fixed points, up-type (10) vs down-type (5bar) hierarchy, automatic freezing,
and E8-type 5-10-10 Yukawa coupling / CKM angle test.
Zero random numbers.

Usage: /usr/bin/python3 tri_loop_114d_su5_5_10_yukawa_map_v0.py
"""
import math
import pathlib
import time
import numpy as np
from hexagon_exp6_54d_kappa_v0 import su5_generators, sandwich, tri

HERE = pathlib.Path(__file__).resolve().parent
OUT = HERE / "results" / "tri_loop_114d_su5_5_10_yukawa_map_v0.txt"
lines = []


def log(s=""):
    print(s, flush=True)
    lines.append(str(s))


def build_su5_reps():
    """Return f_{abc} (24^3), real 10x10 rep R10 (5+5bar), real 20x20 rep R20 (10+10bar)."""
    gens = su5_generators()  # 24 anti-Hermitian 5x5 matrices, Tr(T^a T^b) = -1/2 delta_ab
    f = np.zeros((24, 24, 24))
    for a in range(24):
        for b in range(24):
            C = gens[a] @ gens[b] - gens[b] @ gens[a]
            for c in range(24):
                f[a, b, c] = -2.0 * np.real(np.trace(C @ gens[c]))

    def realify(M):
        n = M.shape[0]
        R = np.zeros((2 * n, 2 * n))
        R[:n, :n] = M.real
        R[:n, n:] = -M.imag
        R[n:, :n] = M.imag
        R[n:, n:] = M.real
        return R

    R10 = [realify(g) for g in gens]

    # Build 10 = Lambda^2(5) complex 10x10 rep
    pairs = [(i, j) for i in range(5) for j in range(i + 1, 5)]
    idx = {p: k for k, p in enumerate(pairs)}
    G10 = []
    for g in gens:
        M = np.zeros((10, 10), dtype=complex)
        for col, (i, j) in enumerate(pairs):
            # g(e_i ^ e_j) = sum_k g[k,i] (e_k ^ e_j) + sum_k g[k,j] (e_i ^ e_k)
            for k in range(5):
                if k != j:
                    sgn = 1.0 if k < j else -1.0
                    p = (k, j) if k < j else (j, k)
                    M[idx[p], col] += sgn * g[k, i]
                if k != i:
                    sgn = 1.0 if i < k else -1.0
                    p = (i, k) if i < k else (k, i)
                    M[idx[p], col] += sgn * g[k, j]
        G10.append(M)
    R20 = [realify(M) for M in G10]
    return gens, f, R10, R20, pairs


def build_114_basis(f, R10, R20):
    """Build 114D tensor T(a, Y5, Y10) where Y5, Y10 in Herm(3).
    Indices: 0..23 = su(5), 24..53 = 3x10 (5+5bar), 54..113 = 3x20 (10+10bar).
    """
    # Verify Casimir & Dynkin indices
    C2_5 = -sum(R @ R for R in R10)[0, 0]
    C2_10 = -sum(R @ R for R in R20)[0, 0]
    T_5 = -np.trace(R10[0] @ R10[0]) / 2.0  # complex rep Tr(T^a T^b) = -T(R) delta_ab -> real is 2x
    T_10 = -np.trace(R20[0] @ R20[0]) / 2.0
    log(f"    Casimir check: C2(5)={C2_5:.6f} (12/5={12/5:.6f}), C2(10)={C2_10:.6f} (18/5={18/5:.6f})")
    log(f"    Dynkin check : T(5)={T_5:.6f} (1/2=0.5), T(10)={T_10:.6f} (3/2=1.5)")

    def make_T(a, Y5, Y10):
        T = np.zeros((114, 114, 114))
        T[:24, :24, :24] = a * f
        # 5+5bar block: same convention as 54D (T[a, o_c, o_d] = -Re(Y_cd)*R10 - Im(Y_cd)*J*R10)
        J10 = np.zeros((10, 10))
        J10[:5, 5:] = -np.eye(5)
        J10[5:, :5] = np.eye(5)
        for c in range(3):
            oc = 24 + 10 * c
            for d in range(3):
                od = 24 + 10 * d
                yr, yi = Y5[c, d].real, Y5[c, d].imag
                if yr == 0.0 and yi == 0.0:
                    continue
                for g in range(24):
                    M = -(yr * R10[g] + yi * (J10 @ R10[g]))
                    T[g, oc:oc + 10, od:od + 10] = M
                    T[oc:oc + 10, od:od + 10, g] = M
                    T[oc:oc + 10, g, od:od + 10] = -M
        # 10+10bar block
        J20 = np.zeros((20, 20))
        J20[:10, 10:] = -np.eye(10)
        J20[10:, :10] = np.eye(10)
        for c in range(3):
            oc = 54 + 20 * c
            for d in range(3):
                od = 54 + 20 * d
                yr, yi = Y10[c, d].real, Y10[c, d].imag
                if yr == 0.0 and yi == 0.0:
                    continue
                for g in range(24):
                    M = -(yr * R20[g] + yi * (J20 @ R20[g]))
                    T[g, oc:oc + 20, od:od + 20] = M
                    T[oc:oc + 20, od:od + 20, g] = M
                    T[oc:oc + 20, g, od:od + 20] = -M
        return T

    return make_T


def extract_114_coords(T, f, R10, R20):
    """Project 114D tensor back to (a, Y5, Y10) and measure closure leak."""
    # ||f||^2 = 120
    a = float(np.sum(T[:24, :24, :24] * f) / np.sum(f * f))
    J10 = np.zeros((10, 10))
    J10[:5, 5:] = -np.eye(5)
    J10[5:, :5] = np.eye(5)
    J20 = np.zeros((20, 20))
    J20[:10, 10:] = -np.eye(10)
    J20[10:, :10] = np.eye(10)

    nR10 = sum(np.sum(R * R) for R in R10)  # 24 * 1 = 24
    nR20 = sum(np.sum(R * R) for R in R20)  # 24 * 3 = 72

    Y5 = np.zeros((3, 3), dtype=complex)
    for c in range(3):
        oc = 24 + 10 * c
        for d in range(3):
            od = 24 + 10 * d
            sr = 0.0
            si = 0.0
            for g in range(24):
                blk = T[g, oc:oc + 10, od:od + 10]
                sr += -np.sum(blk * R10[g])
                si += -np.sum(blk * (J10 @ R10[g]))
            Y5[c, d] = (sr + 1j * si) / nR10

    Y10 = np.zeros((3, 3), dtype=complex)
    for c in range(3):
        oc = 54 + 20 * c
        for d in range(3):
            od = 54 + 20 * d
            sr = 0.0
            si = 0.0
            for g in range(24):
                blk = T[g, oc:oc + 20, od:od + 20]
                sr += -np.sum(blk * R20[g])
                si += -np.sum(blk * (J20 @ R20[g]))
            Y10[c, d] = (sr + 1j * si) / nR20

    return a, Y5, Y10


def exact_3line_map(a, Y5, Y10, coeffs):
    c_a3, c_53, c_103, c_5a, c_5y, c_10a, c_10y = coeffs
    a_p = c_a3 * (a ** 3) + c_53 * np.real(np.trace(Y5 @ Y5 @ Y5)) + c_103 * np.real(np.trace(Y10 @ Y10 @ Y10))
    Y5_p = c_5a * a * (Y5 @ Y5) + c_5y * (Y5 @ Y5 @ Y5)
    Y10_p = c_10a * a * (Y10 @ Y10) + c_10y * (Y10 @ Y10 @ Y10)
    return float(a_p), Y5_p, Y10_p


def build_5_10_10_tensor(pairs):
    """Build SU(5)-invariant real antisymmetric 3-tensor on (5+5bar) x (10+10bar) x (10+10bar)
    from eps_{ijklm} v^i w^{jk} u^{lm} (standard SU(5) up-type Yukawa / E8 structure constant).
    """
    # Compute 5D Levi-Civita
    eps = np.zeros((5, 5, 5, 5, 5))
    import itertools
    for perm in itertools.permutations(range(5)):
        # sign of permutation
        inv = sum(1 for a in range(5) for b in range(a + 1, 5) if perm[a] > perm[b])
        eps[perm] = -1.0 if (inv % 2) else 1.0

    # Complex coupling C[i, p, q] = eps[i, p0, p1, q0, q1] for i in 0..4, p,q in 0..9
    C = np.zeros((5, 10, 10))
    for i in range(5):
        for p, (j, k) in enumerate(pairs):
            for q, (l, m) in enumerate(pairs):
                C[i, p, q] = eps[i, j, k, l, m]
    # Realified Re(v_i w_p u_q) = vr*wr*ur - vr*wi*ui - vi*wr*ui - vi*wi*ur
    # Return block of shape (10, 20, 20)
    B = np.zeros((10, 20, 20))
    B[:5, :10, :10] = C
    B[:5, 10:, 10:] = -C
    B[5:, :10, 10:] = -C
    B[5:, 10:, :10] = -C
    return B


def main():
    t0 = time.time()
    log("=" * 98)
    log("Verification Z1: 114D SU(5) + 3(5+5bar) + 3(10+10bar) Exact Matrix Map & E8-type 5-10-10 Audit")
    log("=" * 98)

    gens, f, R10, R20, pairs = build_su5_reps()
    make_T = build_114_basis(f, R10, R20)

    # [1] Check exact norm formula and extract exact coefficients of the 3-line map
    log("\n[1] Norm formula and exact 3-line matrix map extraction on 114D:")
    Z3 = np.zeros((3, 3), dtype=complex)
    I1 = np.diag([1.0, 0.0, 0.0]).astype(complex)
    n_a = np.sum(make_T(1.0, Z3, Z3) ** 2)
    n_5 = np.sum(make_T(0.0, I1, Z3) ** 2)
    n_10 = np.sum(make_T(0.0, Z3, I1) ** 2)
    log(f"    Norm weights: ||B_f||^2 = {n_a:.1f}, ||B5_00||^2 = {n_5:.1f}, ||B10_00||^2 = {n_10:.1f}")
    log(f"    Exact norm: ||T(a,Y5,Y10)||_F^2 = {n_a:.0f} a^2 + {n_5:.0f} Tr(Y5^2) + {n_10:.0f} Tr(Y10^2)")

    # Extract coefficients from pure probes
    # Probe 1: a=1, Y5=0, Y10=0
    a1, _, _ = extract_114_coords(tri(make_T(1.0, Z3, Z3)), f, R10, R20)
    # Probe 2: a=0, Y5=I1, Y10=0
    a2, y5_2, _ = extract_114_coords(tri(make_T(0.0, I1, Z3)), f, R10, R20)
    # Probe 3: a=0, Y5=0, Y10=I1
    a3, _, y10_3 = extract_114_coords(tri(make_T(0.0, Z3, I1)), f, R10, R20)
    # Probe 4: a=1, Y5=I1, Y10=0 -> extract a*Y5^2 coeff
    _, y5_4, _ = extract_114_coords(tri(make_T(1.0, I1, Z3)), f, R10, R20)
    c_5a = (y5_4[0, 0] - y5_2[0, 0]).real
    # Probe 5: a=1, Y5=0, Y10=I1 -> extract a*Y10^2 coeff
    _, _, y10_5 = extract_114_coords(tri(make_T(1.0, Z3, I1)), f, R10, R20)
    c_10a = (y10_5[0, 0] - y10_3[0, 0]).real

    coeffs = (a1, a2, a3, c_5a, y5_2[0, 0].real, c_10a, y10_3[0, 0].real)
    log("    Extracted exact coefficients:")
    log(f"      a'   = ({coeffs[0]:+.10f}) a^3 + ({coeffs[1]:+.10f}) Tr(Y5^3) + ({coeffs[2]:+.10f}) Tr(Y10^3)")
    log(f"      Y5'  = ({coeffs[3]:+.10f}) a Y5^2  + ({coeffs[4]:+.10f}) Y5^3")
    log(f"      Y10' = ({coeffs[5]:+.10f}) a Y10^2 + ({coeffs[6]:+.10f}) Y10^3")
    # Identify exact rationals
    from fractions import Fraction
    rats = [Fraction(x).limit_denominator(10000) for x in coeffs]
    log("    Exact rational form: " + ", ".join(str(r) for r in rats))

    # Full 114D verification on general NON-COMMUTING complex Hermitian (Y5, Y10)
    Y5_t = np.array([
        [0.41, 0.13 - 0.07j, -0.05 + 0.11j],
        [0.13 + 0.07j, -0.23, 0.09 - 0.04j],
        [-0.05 - 0.11j, 0.09 + 0.04j, 0.17],
    ], dtype=complex)
    Y10_t = np.array([
        [0.29, -0.08 + 0.12j, 0.06 + 0.03j],
        [-0.08 - 0.12j, 0.19, -0.11 + 0.05j],
        [0.06 - 0.03j, -0.11 - 0.05j, -0.31],
    ], dtype=complex)
    a_t = -0.17
    T_t = make_T(a_t, Y5_t, Y10_t)
    norm_err = abs(np.sum(T_t ** 2) - (n_a * a_t ** 2 + n_5 * np.real(np.trace(Y5_t @ Y5_t)) + n_10 * np.real(np.trace(Y10_t @ Y10_t))))
    Tri_t = tri(T_t)
    ap_e, y5p_e, y10p_e = exact_3line_map(a_t, Y5_t, Y10_t, [float(r) for r in rats])
    T_pred = make_T(ap_e, y5p_e, y10p_e)
    rel_err_full = np.linalg.norm(Tri_t - T_pred) / np.linalg.norm(Tri_t)
    log(f"    Full 114D non-commuting test: norm_err = {norm_err:.2e}, full_tensor_rel_err = {rel_err_full:.3e}")

    # [2] Fixed-point analysis & Sector competition (Model A: gauge-mediated 114D)
    log("\n[2] Model A (gauge-mediated 114D): Coexistence & Hierarchy competition (10 vs 5bar):")
    # Compare 10-only vs 5-only vs 5+10 coexistence dynamics under G_kappa
    # Use fast exact 3-line map (verified to <1e-15!)
    r_c = [float(r) for r in rats]

    def norm114(a, Y5, Y10):
        return math.sqrt(n_a * a * a + n_5 * float(np.real(np.trace(Y5 @ Y5))) + n_10 * float(np.real(np.trace(Y10 @ Y10))))

    def step_G(a, Y5, Y10, kappa):
        ap, y5p, y10p = exact_3line_map(a, Y5, Y10, r_c)
        np_ = norm114(ap, y5p, y10p)
        an = (1.0 - kappa) * a + kappa * (ap / np_)
        y5n = (1.0 - kappa) * Y5 + kappa * (y5p / np_)
        y10n = (1.0 - kappa) * Y10 + kappa * (y10p / np_)
        nn = norm114(an, y5n, y10n)
        return an / nn, y5n / nn, y10n / nn

    # Check if equal-copy coexistence (a; y5,y5,y5; y10,y10,y10) has a lambda > 0 fixed point
    # At fixed point: y5' = lam y5 => (-5/6 a + c5 y5) y5 = lam; y10' = lam y10 => (c10a a + c10y y10) y10 = lam
    # Also test equal-perturbation evolution from symmetric coexistence
    for kappa in (0.25, 0.4832):
        # Start from balanced a < 0, Y5 ~ I3, Y10 ~ I3 with identical Z3 perturbation (eps=1e-3, phi=0.32pi)
        eps = 1e-3
        phi = 0.32 * math.pi
        z3 = np.array([1.0 + eps * math.cos(2 * math.pi * k / 3.0 + phi) for k in range(3)])
        z3 = np.sort(z3)[::-1]
        a = -0.25
        Y5 = np.diag(z3).astype(complex)
        Y10 = np.diag(z3).astype(complex)
        nn = norm114(a, Y5, Y10)
        a, Y5, Y10 = a / nn, Y5 / nn, Y10 / nn
        log(f"\n    --- Model A evolution (kappa={kappa}, equal initial Y5=Y10, eps=1e-3, phi=0.32pi) ---")
        log(f"    {'n':>4} | {'||Y10||/||Y5||':>14} | {'[10] y2/y1':>11} | {'[10] y3/y1':>11} | {'[5] y2/y1':>11} | {'[5] y3/y1':>11}")
        for n in range(1, 61):
            a, Y5, Y10 = step_G(a, Y5, Y10, kappa)
            if n in (1, 5, 10, 15, 20, 30, 45, 60):
                e5 = np.sort(np.abs(np.linalg.eigvalsh(Y5)))[::-1]
                e10 = np.sort(np.abs(np.linalg.eigvalsh(Y10)))[::-1]
                n5 = math.sqrt(n_5 * np.sum(e5 ** 2))
                n10 = math.sqrt(n_10 * np.sum(e10 ** 2))
                log(
                    f"    {n:4d} | {n10/(n5+1e-300):14.3e} | "
                    f"{e10[1]/(e10[0]+1e-300):11.3e} | {e10[2]/(e10[0]+1e-300):11.3e} | "
                    f"{e5[1]/(e5[0]+1e-300):11.3e} | {e5[2]/(e5[0]+1e-300):11.3e}"
                )

    # [3] Model B: Adding E8-type SU(5)-invariant 5-10-10 Yukawa coupling B_{5,10,10}
    log("\n[3] Model B: E8-type SU(5)-invariant 5-10-10 Yukawa tensor B_{5,10,10} (full 114D direct Tri):")
    B51010 = build_5_10_10_tensor(pairs)  # shape (10, 20, 20)
    # Build generation-diagonal 5-10-10 tensor in 114D (h_c on each generation c=0,1,2)
    def make_T_B(a, Y5, Y10, h_vec):
        T = make_T(a, Y5, Y10)
        for c in range(3):
            hc = h_vec[c]
            if hc == 0.0:
                continue
            o5 = 24 + 10 * c
            o10 = 54 + 20 * c
            # Antisymmetrize across (5, 10, 10)? Note B51010[i, p, q] is SYMMETRIC in (p, q)!
            # Check symmetry of B51010 in (p, q):
            # In E8, 5 x 10 x 10 is antisymmetric in 3-tensor indices because two 10s have different generations!
            # Wait: check whether B51010 is symmetric in (p,q) first!
            pass
        return T

    sym_diff = np.linalg.norm(B51010 - B51010.transpose(0, 2, 1))
    asym_diff = np.linalg.norm(B51010 + B51010.transpose(0, 2, 1))
    log(f"    B51010 (eps_ijklm) symmetry in (10,10): ||B - B^T|| = {sym_diff:.2e}, ||B + B^T|| = {asym_diff:.2e}")
    log("    ==> Because eps_{ijklm} is SYMMETRIC in exchanging the two 10's, an antisymmetric Lambda^3")
    log("        3-tensor MUST pair TWO DIFFERENT generations (c != d) via eps_{cde} (generation-antisymmetric)!")

    # Construct the unique SU(5)xSU(3)_F invariant Lambda^3 tensor: eps_{cde} eps_{ijklm} 5_c^i 10_d^{jk} 10_e^{lm}
    T_yuk = np.zeros((114, 114, 114))
    eps3 = [(0, 1, 2, 1.0), (1, 2, 0, 1.0), (2, 0, 1, 1.0),
            (0, 2, 1, -1.0), (2, 1, 0, -1.0), (1, 0, 2, -1.0)]
    for c, d, e, sgn in eps3:
        o5 = 24 + 10 * c
        o10d = 54 + 20 * d
        o10e = 54 + 20 * e
        # Place antisymmetrically in all 6 leg permutations of (5_c, 10_d, 10_e)
        # Since B51010[i,p,q] = +B51010[i,q,p], swapping d<->e flips sgn -> totally antisymmetric in Lambda^3!
        T_yuk[o5:o5 + 10, o10d:o10d + 20, o10e:o10e + 20] += sgn * B51010
        T_yuk[o10d:o10d + 20, o10e:o10e + 20, o5:o5 + 10] += sgn * B51010.transpose(1, 2, 0)
        T_yuk[o10e:o10e + 20, o5:o5 + 10, o10d:o10d + 20] += sgn * B51010.transpose(2, 0, 1)

    # Verify T_yuk is strictly in Lambda^3!
    l3_err1 = np.linalg.norm(T_yuk + T_yuk.transpose(1, 0, 2))
    l3_err2 = np.linalg.norm(T_yuk + T_yuk.transpose(0, 2, 1))
    n_yuk = np.sum(T_yuk ** 2)
    log(f"    T_yuk (eps_cde eps_ijklm 5_c 10_d 10_e): ||T_yuk||^2 = {n_yuk:.1f}, Lambda^3 err = ({l3_err1:.2e}, {l3_err2:.2e})")

    # Test Tri on T = a*B_f + y5*B5(I3) + y10*B10(I3) + h*T_yuk (4-var E8-type slice!)
    I3 = np.eye(3, dtype=complex)
    B_f = make_T(1.0, Z3, Z3)
    B_5 = make_T(0.0, I3, Z3)
    B_10 = make_T(0.0, Z3, I3)
    basis4 = [B_f, B_5, B_10, T_yuk]
    norms4 = [np.sum(B * B) for B in basis4]
    log(f"    4-var basis norms: [B_f, B_5, B_10, T_yuk] = {[round(x, 1) for x in norms4]}")

    # Closure check on 4-var slice (a, y5, y10, h)
    T_test4 = -0.17 * B_f + 0.31 * B_5 + 0.23 * B_10 + 0.19 * T_yuk
    Tri_test4 = tri(T_test4)
    proj4 = sum((np.sum(Tri_test4 * B) / nB) * B for B, nB in zip(basis4, norms4))
    leak4 = np.linalg.norm(Tri_test4 - proj4) / np.linalg.norm(Tri_test4)
    log(f"    4-var E8-type slice (a, y5, y10, h) closure leak = {leak4:.3e}")

    # Test non-commuting CKM evolution WITH T_yuk (full 114D direct Tri, kappa=0.25, 40 steps)!
    log("\n    --- Model B full 114D CKM & hierarchy test (with T_yuk, kappa=0.25) ---")
    # Initial non-commuting Y5 and Y10 (angle theta_0 = 20 deg between 1-2 axes)
    th0 = math.radians(20.0)
    U_ckm0 = np.array([
        [math.cos(th0), math.sin(th0), 0.0],
        [-math.sin(th0), math.cos(th0), 0.0],
        [0.0, 0.0, 1.0],
    ], dtype=complex)
    eps = 1e-2
    z3_5 = np.diag([1.0 + eps, 1.0, 1.0 - eps]).astype(complex)
    z3_10 = U_ckm0 @ np.diag([1.0 + eps, 1.0, 1.0 - eps]).astype(complex) @ U_ckm0.T.conj()
    T = make_T(-0.20, 0.30 * z3_5, 0.30 * z3_10) + 0.05 * T_yuk
    T = T / np.linalg.norm(T)
    log(f"    {'n':>3} | {'|a|':>7} | {'|Y5|':>7} | {'|Y10|':>7} | {'|h|':>7} | {'[10] y2/y1':>10} | {'[5] y2/y1':>10} | {'CKM_12(deg)':>11}")
    for n in range(1, 41):
        Tr = tri(T)
        T = 0.75 * T + 0.25 * (Tr / np.linalg.norm(Tr))
        T = T / np.linalg.norm(T)
        if n in (1, 5, 10, 15, 20, 30, 40):
            ac, y5c, y10c = extract_114_coords(T, f, R10, R20)
            hc = float(np.sum(T * T_yuk) / n_yuk)
            w5, v5 = np.linalg.eigh(y5c)
            w10, v10 = np.linalg.eigh(y10c)
            idx5 = np.argsort(np.abs(w5))[::-1]
            idx10 = np.argsort(np.abs(w10))[::-1]
            e5, v5 = np.abs(w5[idx5]), v5[:, idx5]
            e10, v10 = np.abs(w10[idx10]), v10[:, idx10]
            Vckm = np.abs(v10.T.conj() @ v5)
            ang12 = math.degrees(math.asin(min(1.0, Vckm[0, 1])))
            na = math.sqrt(n_a) * abs(ac)
            n5v = math.sqrt(n_5 * np.sum(e5 ** 2))
            n10v = math.sqrt(n_10 * np.sum(e10 ** 2))
            nh = math.sqrt(n_yuk) * abs(hc)
            log(
                f"    {n:3d} | {na:7.4f} | {n5v:7.4f} | {n10v:7.4f} | {nh:7.4f} | "
                f"{e10[1]/(e10[0]+1e-300):10.3e} | {e5[1]/(e5[0]+1e-300):10.3e} | {ang12:11.4f}"
            )

    log(f"\nElapsed: {time.time() - t0:.2f} s")
    OUT.write_text("\n".join(lines) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
