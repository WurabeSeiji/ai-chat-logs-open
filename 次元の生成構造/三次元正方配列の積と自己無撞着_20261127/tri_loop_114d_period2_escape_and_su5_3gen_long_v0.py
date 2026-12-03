#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Single Verification (Option A):
  [1] Identify the exact destination of the 99.999% norm escape in full 114D at kappa=0.6408
      (10-block squared-norm decomposition, Lambda^3 check, SU(5) invariance check,
       eigenvalue/period diagnosis at n=100).
  [2] Long-term sweep (n = 100,000 steps) of 3-generation + non-commuting CKM dynamics
      under SU(5) protection:
      (2a) Model A (h=0): exact 3-line matrix map (a, Y5, Y10) across kappa in [0.56, 0.665]
           for two initial conditions (near-degenerate & hierarchical, CKM0=20 deg).
      (2b) Model B (h!=0): check whether SU(5)-invariant diagonal 10-variable space
           (a; y5_1,y5_2,y5_3; y10_1,y10_2,y10_3; h_1,h_2,h_3) closes under full 114D Tri,
           and if so extract exact closed map & run n = 100,000 long-term sweep!

Zero random numbers, zero new normalizations.
Saves:
  results/tri_loop_114d_period2_escape_and_su5_3gen_long_v0.txt
  results/tri_loop_114d_period2_escape_and_su5_3gen_long_v0.csv

Usage: /usr/bin/python3 tri_loop_114d_period2_escape_and_su5_3gen_long_v0.py
"""
import csv
import math
import pathlib
import time
import numpy as np

from hexagon_exp6_54d_kappa_v0 import tri
from tri_loop_114d_su5_5_10_yukawa_map_v0 import build_5_10_10_tensor
from tri_loop_114d_sm_breaking_freeze_v0 import build_sm_aligned_su5_generators, realify
from tri_loop_114d_period2_coexistence_deep_v0 import SQ4, step_G4

HERE = pathlib.Path(__file__).resolve().parent
OUT_TXT = HERE / "results" / "tri_loop_114d_period2_escape_and_su5_3gen_long_v0.txt"
OUT_CSV = HERE / "results" / "tri_loop_114d_period2_escape_and_su5_3gen_long_v0.csv"
lines = []


def log(s=""):
    print(s, flush=True)
    lines.append(str(s))


def block_decomp_114(T):
    """Exact squared-norm decomposition of a 114D 3-tensor into the 10 unordered sector triples
    from {g: 0..23, 5: 24..53, 10: 54..113}."""
    sl = {"g": slice(0, 24), "5": slice(24, 54), "10": slice(54, 114)}
    keys = ["g", "5", "10"]
    out = {}
    for i, a in enumerate(keys):
        for j in range(i, 3):
            b = keys[j]
            for k in range(j, 3):
                c = keys[k]
                # sum over all distinct ordered permutations of (a, b, c)
                perms = set([(a, b, c), (a, c, b), (b, a, c), (b, c, a), (c, a, b), (c, b, a)])
                s = 0.0
                for p, q, r in perms:
                    blk = T[sl[p], sl[q], sl[r]]
                    s += float(np.sum(blk * blk))
                out[f"({a},{b},{c})"] = s
    return out


def er_herm(Y):
    w, v = np.linalg.eigh(Y)
    idx = np.argsort(np.abs(w))[::-1]
    ev = np.abs(w[idx]); v = v[:, idx]
    return ev[1] / (ev[0] + 1e-300), ev[2] / (ev[0] + 1e-300), ev, v


def main():
    t0 = time.time()
    log("=" * 108)
    log("Option A Audit: (1) Full 114D Escape Destination & (2) SU(5)-Protected 3-Gen Long Sweep (n=100,000)")
    log("=" * 108)

    # Setup 114D basis
    gens = build_sm_aligned_su5_generators()
    f = np.zeros((24, 24, 24))
    for a in range(24):
        for b in range(24):
            C = gens[a] @ gens[b] - gens[b] @ gens[a]
            for c in range(24):
                f[a, b, c] = -2.0 * np.real(np.trace(C @ gens[c]))
    R10 = [realify(g) for g in gens]
    pairs = [(i, j) for i in range(5) for j in range(i + 1, 5)]
    idx_p = {p: k for k, p in enumerate(pairs)}
    G10 = []
    for g in gens:
        M = np.zeros((10, 10), dtype=complex)
        for col, (i, j) in enumerate(pairs):
            for k in range(5):
                if k != j:
                    sgn = 1.0 if k < j else -1.0
                    p = (k, j) if k < j else (j, k)
                    M[idx_p[p], col] += sgn * g[k, i]
                if k != i:
                    sgn = 1.0 if i < k else -1.0
                    p = (i, k) if i < k else (k, i)
                    M[idx_p[p], col] += sgn * g[k, j]
        G10.append(M)
    R20 = [realify(M) for M in G10]
    J10 = np.zeros((10, 10)); J10[:5, 5:] = -np.eye(5); J10[5:, :5] = np.eye(5)
    J20 = np.zeros((20, 20)); J20[:10, 10:] = -np.eye(10); J20[10:, :10] = np.eye(10)
    B51010 = build_5_10_10_tensor(pairs)

    def make_T_114(a, Y5, Y10, h_vec=(0.0, 0.0, 0.0)):
        T = np.zeros((114, 114, 114))
        T[:24, :24, :24] = a * f
        for c in range(3):
            oc5, oc10 = 24 + 10 * c, 54 + 20 * c
            for d in range(3):
                od5, od10 = 24 + 10 * d, 54 + 20 * d
                if abs(Y5[c, d]) > 0:
                    for g in range(24):
                        M = -(Y5[c, d].real * R10[g] + Y5[c, d].imag * (J10 @ R10[g]))
                        T[g, oc5:oc5 + 10, od5:od5 + 10] = M
                        T[oc5:oc5 + 10, od5:od5 + 10, g] = M
                        T[oc5:oc5 + 10, g, od5:od5 + 10] = -M
                if abs(Y10[c, d]) > 0:
                    for g in range(24):
                        M = -(Y10[c, d].real * R20[g] + Y10[c, d].imag * (J20 @ R20[g]))
                        T[g, oc10:oc10 + 20, od10:od10 + 20] = M
                        T[oc10:oc10 + 20, od10:od10 + 20, g] = M
                        T[oc10:oc10 + 20, g, od10:od10 + 20] = -M
        # Generation-dependent h_vec = (h0, h1, h2) on eps_{cde} 5_c 10_d 10_e
        eps3 = [(0, 1, 2, 1.0), (1, 2, 0, 1.0), (2, 0, 1, 1.0),
                (0, 2, 1, -1.0), (2, 1, 0, -1.0), (1, 0, 2, -1.0)]
        for c, d, e, sgn in eps3:
            hc = h_vec[c]
            if hc == 0.0:
                continue
            o5, o10d, o10e = 24 + 10 * c, 54 + 20 * d, 54 + 20 * e
            T[o5:o5 + 10, o10d:o10d + 20, o10e:o10e + 20] += hc * sgn * B51010
            T[o10d:o10d + 20, o10e:o10e + 20, o5:o5 + 10] += hc * sgn * B51010.transpose(1, 2, 0)
            T[o10e:o10e + 20, o5:o5 + 10, o10d:o10d + 20] += hc * sgn * B51010.transpose(2, 0, 1)
        return T

    # Build SU(5) infinitesimal action matrix L_g (114x114) for a sample generator g=0 and g=11 (U(1)_Y) and g=12 (X)
    def su5_114_gen(g_idx):
        L = np.zeros((114, 114))
        # adjoint on 0..23: (ad_g)_{bc} = f[g, c, b]? Check: [T_g, T_c] = f_{gcb} T_b -> (ad_g)_{bc} = f[g, c, b]
        L[:24, :24] = f[g_idx].T
        for c in range(3):
            L[24 + 10 * c:34 + 10 * c, 24 + 10 * c:34 + 10 * c] = R10[g_idx]
            L[54 + 20 * c:74 + 20 * c, 54 + 20 * c:74 + 20 * c] = R20[g_idx]
        return L

    def su5_invariance_err(T):
        """Measure max_g || L_g . T || / ||T|| across sample su(5) generators (su3, su2, u1, X)."""
        max_e = 0.0
        for g_idx in (0, 8, 11, 12):
            L = su5_114_gen(g_idx)
            # (L . T)_{ijk} = L_{ip} T_{pjk} + L_{jp} T_{ipk} + L_{kp} T_{ijp}
            dT = np.einsum("ip,pjk->ijk", L, T) + np.einsum("jp,ipk->ijk", L, T) + np.einsum("kp,ijp->ijk", L, T)
            max_e = max(max_e, float(np.linalg.norm(dT)))
        return max_e

    # =========================================================================
    # PART 1: Exact identification of the 99.999% escape destination at kappa=0.6408
    # =========================================================================
    log("\n[PART 1] Identifying the 99.999% escape destination in full 114D (kappa=0.6408, n=1..100):")
    kap = 0.6408
    u0 = np.array([-0.35, 0.60, 0.60, 0.35], dtype=float)
    u0 /= float(np.linalg.norm(u0))
    u_attr = u0.copy()
    for _ in range(2000):
        u_attr = step_G4(u_attr, kap)
    a0, y5_0, y10_0, h0 = u_attr / SQ4
    th0 = math.radians(20.0)
    U0 = np.array([[math.cos(th0), math.sin(th0), 0.0],
                   [-math.sin(th0), math.cos(th0), 0.0],
                   [0.0, 0.0, 1.0]], dtype=complex)
    Y5_init  = y5_0  * np.diag([1.05, 1.00, 0.95]).astype(complex)
    Y10_init = y10_0 * (U0 @ np.diag([1.05, 1.00, 0.95]).astype(complex) @ U0.T.conj())
    T = make_T_114(a0, Y5_init, Y10_init, (h0, h0, h0))
    T /= float(np.linalg.norm(T))
    log(f"    Initial SU(5) invariance err = {su5_invariance_err(T):.2e}")

    T_prev2 = None
    T_prev1 = None
    for n in range(1, 101):
        Tr = tri(T)
        T = (1.0 - kap) * T + kap * (Tr / float(np.linalg.norm(Tr)))
        T /= float(np.linalg.norm(T))
        if n == 98:
            T_prev2 = T.copy()
        elif n == 99:
            T_prev1 = T.copy()
        if n in (1, 20, 30, 40, 60, 100):
            bd = block_decomp_114(T)
            top = sorted(bd.items(), key=lambda kv: -kv[1])[:5]
            top_str = ", ".join(f"{k}:{v:.4f}" for k, v in top)
            l3_e = float(np.linalg.norm(T + T.transpose(1, 0, 2)))
            su5_e = su5_invariance_err(T)
            log(f"    n={n:3d} | Lambda3_err={l3_e:.2e} | SU5_err={su5_e:.2e} | top blocks: {top_str}")

    # Diagnose n=100 state in detail!
    Tr100 = tri(T)
    lam100 = float(np.sum(Tr100 * T))
    nTr100 = float(np.linalg.norm(Tr100))
    cos100 = lam100 / (nTr100 + 1e-300)
    d1 = float(np.linalg.norm(T - T_prev1))
    d2 = float(np.linalg.norm(T - T_prev2))
    log(f"    n=100 diagnosis: <Tri(T),T>={lam100:+.6e}, ||Tri(T)||={nTr100:.6e}, cos(Tri,T)={cos100:+.6f}")
    log(f"    n=100 period check: ||T(100)-T(99)||={d1:.3e}, ||T(100)-T(98)||={d2:.3e}")
    # Check active indices in T(100) (how many of the 114 dimensions carry norm > 1e-3)
    slice_norms = np.array([float(np.linalg.norm(T[j])) for j in range(114)])
    active_g  = int(np.sum(slice_norms[:24] > 1e-3))
    active_5  = int(np.sum(slice_norms[24:54] > 1e-3))
    active_10 = int(np.sum(slice_norms[54:] > 1e-3))
    log(f"    n=100 active slices (>1e-3): g={active_g}/24, 5={active_5}/30, 10={active_10}/60")
    log(f"    n=100 top 10 slice norms (idx:norm): " +
        ", ".join(f"{idx}:{slice_norms[idx]:.4f}" for idx in np.argsort(slice_norms)[::-1][:10]))
    # Check if the dominant block at n=100 is inside g (24D), 5 (30D), or 10 (60D), and check its Frobenius norm^2
    bd100 = block_decomp_114(T)
    log("    n=100 FULL 10-block decomposition: " + ", ".join(f"{k}={v:.5f}" for k, v in bd100.items()))

    # =========================================================================
    # PART 2a: SU(5)-Protected Model A (h=0) Exact 3-Line Matrix Map (n=100,000!)
    # =========================================================================
    log("\n[PART 2a] SU(5)-Protected Model A (h=0): Exact 3-Line Matrix Map (a, Y5, Y10) Long Sweep (n=100,000):")
    # Exact 3-line map from Rapid Report J (verified to 5.63e-16):
    #   a'   = -5/2 a^3 - 1/2 Tr(Y5^3) - 3/2 Tr(Y10^3)
    #   Y5'  = -5/2 a Y5^2  + 1/10 Y5^3
    #   Y10' = -5/2 a Y10^2 - 11/10 Y10^3
    #   ||T||^2 = 120 a^2 + 72 Tr(Y5^2) + 216 Tr(Y10^2)
    def norm_A(a, Y5, Y10):
        return math.sqrt(120.0 * a * a + 72.0 * float(np.real(np.trace(Y5 @ Y5))) + 216.0 * float(np.real(np.trace(Y10 @ Y10))))

    def step_A_mat(a, Y5, Y10, kap):
        Y5_2 = Y5 @ Y5
        Y10_2 = Y10 @ Y10
        Y5_3 = Y5_2 @ Y5
        Y10_3 = Y10_2 @ Y10
        ap = -2.5 * a**3 - 0.5 * float(np.real(np.trace(Y5_3))) - 1.5 * float(np.real(np.trace(Y10_3)))
        y5p = -2.5 * a * Y5_2 + 0.1 * Y5_3
        y10p = -2.5 * a * Y10_2 - 1.1 * Y10_3
        np_ = norm_A(ap, y5p, y10p)
        an = (1.0 - kap) * a + kap * (ap / np_)
        y5n = (1.0 - kap) * Y5 + kap * (y5p / np_)
        y10n = (1.0 - kap) * Y10 + kap * (y10p / np_)
        nn = norm_A(an, y5n, y10n)
        return an / nn, y5n / nn, y10n / nn

    csv_rows = []
    kaps_2a = [0.56, 0.60, 0.62, 0.6408, 0.655, 0.660, 0.665]
    for init_name, diag0 in [
        ("near_deg(1.05,1.00,0.95)", [1.05, 1.00, 0.95]),
        ("hier(1.00,0.70,0.30)",     [1.00, 0.70, 0.30]),
    ]:
        log(f"\n    --- Model A SU(5)-protected 3-gen + CKM0=20 deg | init={init_name} | n=100,000 ---")
        log(f"    {'kappa':>7} | {'||a||':>6} {'||5||':>6} {'||10||':>6} | {'[5] y2/y1, y3/y1':>19} | {'[10] y2/y1, y3/y1':>19} | {'CKM12(deg)':>10} | {'P':>2}")
        for kap2 in kaps_2a:
            a = -0.04
            Y5 = 0.04 * np.diag(diag0).astype(complex)
            Y10 = 0.04 * (U0 @ np.diag(diag0).astype(complex) @ U0.T.conj())
            nn = norm_A(a, Y5, Y10)
            a, Y5, Y10 = a / nn, Y5 / nn, Y10 / nn
            prev1 = prev2 = None
            for n in range(1, 100001):
                a, Y5, Y10 = step_A_mat(a, Y5, Y10, kap2)
                if n == 99998:
                    prev2 = (a, Y5.copy(), Y10.copy())
                elif n == 99999:
                    prev1 = (a, Y5.copy(), Y10.copy())
            na = math.sqrt(120.0) * abs(a)
            n5 = math.sqrt(72.0 * float(np.real(np.trace(Y5 @ Y5))))
            n10 = math.sqrt(216.0 * float(np.real(np.trace(Y10 @ Y10))))
            r5_2, r5_3, _, v5 = er_herm(Y5)
            r10_2, r10_3, _, v10 = er_herm(Y10)
            ang = math.degrees(math.asin(min(1.0, float(np.abs(v10.T.conj() @ v5)[0, 1]))))
            e1 = abs(a - prev1[0]) + np.linalg.norm(Y5 - prev1[1]) + np.linalg.norm(Y10 - prev1[2])
            e2 = abs(a - prev2[0]) + np.linalg.norm(Y5 - prev2[1]) + np.linalg.norm(Y10 - prev2[2])
            P = 1 if e1 < 1e-8 else (2 if e2 < 1e-8 else 0)
            log(
                f"    {kap2:7.4f} | {na:6.4f} {n5:6.4f} {n10:6.4f} | "
                f"({r5_2:.3e},{r5_3:.3e}) | ({r10_2:.3e},{r10_3:.3e}) | {ang:10.4f} | {P:2d}"
            )
            csv_rows.append({
                "model": f"ModelA_{init_name}", "kappa": kap2, "n_steps": 100000, "period": P,
                "norm_a": na, "norm_5": n5, "norm_10": n10, "norm_h": 0.0,
                "y21_5": r5_2, "y31_5": r5_3, "y21_10": r10_2, "y31_10": r10_3, "ckm12_deg": ang,
            })

    # =========================================================================
    # PART 2b: Check closure of SU(5)-invariant diagonal 10-var Model B (a; y5_c; y10_c; h_c)
    # =========================================================================
    log("\n[PART 2b] Checking SU(5)-invariant 10-var diagonal Model B (a; y5_1..3; y10_1..3; h_1..3) closure:")
    y5_t = np.diag([0.31, -0.17, 0.23]).astype(complex)
    y10_t = np.diag([-0.19, 0.29, -0.13]).astype(complex)
    h_t = (0.11, -0.07, 0.19)
    T10_test = make_T_114(-0.21, y5_t, y10_t, h_t)
    Tr10_test = tri(T10_test)
    # Project Tr10_test back onto the 10-var basis (B_f; B5_cc; B10_cc; Tyuk_c)
    basis10 = [make_T_114(1.0, np.zeros((3, 3), dtype=complex), np.zeros((3, 3), dtype=complex))]
    for c in range(3):
        E = np.zeros((3, 3), dtype=complex); E[c, c] = 1.0
        basis10.append(make_T_114(0.0, E, np.zeros((3, 3), dtype=complex)))
    for c in range(3):
        E = np.zeros((3, 3), dtype=complex); E[c, c] = 1.0
        basis10.append(make_T_114(0.0, np.zeros((3, 3), dtype=complex), E))
    for c in range(3):
        hv = [0.0, 0.0, 0.0]; hv[c] = 1.0
        basis10.append(make_T_114(0.0, np.zeros((3, 3), dtype=complex), np.zeros((3, 3), dtype=complex), hv))
    norms10 = [float(np.sum(B * B)) for B in basis10]
    proj10 = sum((float(np.sum(Tr10_test * B)) / nB) * B for B, nB in zip(basis10, norms10))
    leak10 = float(np.linalg.norm(Tr10_test - proj10) / np.linalg.norm(Tr10_test))
    log(f"    10-var diagonal Model B closure leak = {leak10:.3e}")
    if leak10 < 1e-12:
        log("    ==> EXACT CLOSURE! Extracting exact 10-var cubic map and running n=100,000 long sweep...")
        # By Z3 permutation symmetry and structure of 4-var exact polynomial:
        # Let's check exact formula:
        #   a'     = -5/2 a^3 - 1/2 sum(y5_c^3) - 3/2 sum(y10_c^3)
        #   y5_c'  = -5/2 a y5_c^2 + 1/10 y5_c^3 - 6 (y10_d + y10_e) h_c^2   [wait: check directly!]
        #   y10_c' = -5/2 a y10_c^2 - 11/10 y10_c^3 - 2(y5_d h_d^2 + y5_e h_e^2) - 4(y10_e h_d^2 + y10_d h_e^2)?
        #   h_c'   = -6/5 (y5_c (y10_d + y10_e) + 2 y10_d y10_e) h_c?
        # Verify directly by probing the 3-gen coupling coefficients!
        def proj_10(T):
            return np.array([float(np.sum(T * B)) / nB for B, nB in zip(basis10, norms10)])

        # Probe h_0 = 1 with y10_1 = 1 (and y10_2 = 0) -> check y5_0', y10_1', y10_2', h_0'
        c_p1 = proj_10(tri(make_T_114(0.0, np.zeros((3, 3), dtype=complex), np.diag([0, 1, 0]).astype(complex), (1, 0, 0))))
        c_p2 = proj_10(tri(make_T_114(0.0, np.diag([1, 0, 0]).astype(complex), np.zeros((3, 3), dtype=complex), (1, 0, 0))))
        c_p3 = proj_10(tri(make_T_114(0.0, np.diag([1, 0, 0]).astype(complex), np.diag([0, 1, 0]).astype(complex), (1, 0, 0))))
        c_p4 = proj_10(tri(make_T_114(0.0, np.zeros((3, 3), dtype=complex), np.diag([0, 1, 1]).astype(complex), (1, 0, 0))))
        log(f"    Probe(y10_1=1, h0=1): y5_0'={c_p1[1]:+.4f}, y10_1'={c_p1[5]:+.4f}, y10_2'={c_p1[6]:+.4f}, h0'={c_p1[7]:+.4f}")
        log(f"    Probe(y5_0=1, h0=1) : y10_1'={c_p2[5]:+.4f}, y10_2'={c_p2[6]:+.4f}, h0'={c_p2[7]:+.4f}")
        log(f"    Probe(y5_0=1,y10_1=1,h0=1): h0'={c_p3[7]:+.4f}")
        log(f"    Probe(y10_1=1,y10_2=1,h0=1): h0'={c_p4[7]:+.4f}")

        # Construct exact 10-var map from probes & verify against Tr10_test!
        # From probes:
        k_5_10h2 = c_p1[1]                 # coeff of y10_d * h_c^2 in y5_c' (for d != c)
        k_10_10self_h2 = c_p1[5] - (-1.1)  # coeff of y10_d * h_c^2 in y10_d'
        k_10_10other_h2 = c_p1[6]          # coeff of y10_d * h_c^2 in y10_e'
        k_10_5h2 = c_p2[5]                 # coeff of y5_c * h_c^2 in y10_d'
        k_h_10sq = c_p1[7]                 # coeff of y10_d^2 * h_c in h_c'
        k_h_5_10 = c_p3[7] - c_p1[7]       # coeff of y5_c * y10_d * h_c in h_c'
        k_h_10d_10e = c_p4[7] - 2 * c_p1[7]# coeff of y10_d * y10_e * h_c in h_c'

        def map_10var(x):
            a = x[0]
            y5 = x[1:4]
            y10 = x[4:7]
            h = x[7:10]
            out = np.zeros(10)
            out[0] = -2.5 * a**3 - 0.5 * np.sum(y5**3) - 1.5 * np.sum(y10**3)
            for c in range(3):
                d, e = (c + 1) % 3, (c + 2) % 3
                out[1 + c] = -2.5 * a * y5[c]**2 + 0.1 * y5[c]**3 + k_5_10h2 * (y10[d] + y10[e]) * h[c]**2
                out[4 + c] = (
                    -2.5 * a * y10[c]**2 - 1.1 * y10[c]**3
                    + k_10_5h2 * (y5[d] * h[d]**2 + y5[e] * h[e]**2)
                    + k_10_10self_h2 * y10[c] * (h[d]**2 + h[e]**2)
                    + k_10_10other_h2 * (y10[e] * h[d]**2 + y10[d] * h[e]**2)
                )
                out[7 + c] = (
                    k_h_5_10 * y5[c] * (y10[d] + y10[e])
                    + k_h_10sq * (y10[d]**2 + y10[e]**2)
                    + k_h_10d_10e * y10[d] * y10[e]
                ) * h[c]
            return out

        x_t = np.array([-0.21, 0.31, -0.17, 0.23, -0.19, 0.29, -0.13, 0.11, -0.07, 0.19])
        p_exact = proj_10(Tr10_test)
        p_pred = map_10var(x_t)
        err_10 = float(np.linalg.norm(p_exact - p_pred) / np.linalg.norm(p_exact))
        log(f"    Independent 10-var Model B polynomial rel_err = {err_10:.3e}")

        if err_10 < 1e-12:
            w10 = np.array(norms10)
            def n10v(x): return math.sqrt(float(np.sum(w10 * x * x)))
            log(f"\n    --- Model B SU(5)-protected 10-var 3-gen Long Sweep (n=100,000) ---")
            log(f"    {'kappa':>7} | {'||a||':>6} {'||5||':>6} {'||10||':>6} {'||h||':>6} | {'[5] y2/y1, y3/y1':>19} | {'[10] y2/y1, y3/y1':>19} | {'[h] h2/h1, h3/h1':>19} | {'P':>2}")
            for kap2 in kaps_2a:
                # Start near COEXIST_4(P=2) with 3-gen split (1.05, 1.00, 0.95)
                x = np.array([
                    a0,
                    y5_0 * 1.05, y5_0 * 1.00, y5_0 * 0.95,
                    y10_0 * 1.05, y10_0 * 1.00, y10_0 * 0.95,
                    h0 * 1.02, h0 * 1.00, h0 * 0.98,
                ])
                x /= n10v(x)
                p1 = p2 = None
                for n in range(1, 100001):
                    xp = map_10var(x)
                    xp /= n10v(xp)
                    x = (1.0 - kap2) * x + kap2 * xp
                    x /= n10v(x)
                    if n == 99998: p2 = x.copy()
                    elif n == 99999: p1 = x.copy()
                na = math.sqrt(w10[0]) * abs(x[0])
                n5 = math.sqrt(float(np.sum(w10[1:4] * x[1:4]**2)))
                n10 = math.sqrt(float(np.sum(w10[4:7] * x[4:7]**2)))
                nh = math.sqrt(float(np.sum(w10[7:10] * x[7:10]**2)))
                s5 = np.sort(np.abs(x[1:4]))[::-1]
                s10 = np.sort(np.abs(x[4:7]))[::-1]
                sh = np.sort(np.abs(x[7:10]))[::-1]
                P = 1 if np.linalg.norm(x - p1) < 1e-8 else (2 if np.linalg.norm(x - p2) < 1e-8 else 0)
                log(
                    f"    {kap2:7.4f} | {na:6.4f} {n5:6.4f} {n10:6.4f} {nh:6.4f} | "
                    f"({s5[1]/(s5[0]+1e-300):.3e},{s5[2]/(s5[0]+1e-300):.3e}) | "
                    f"({s10[1]/(s10[0]+1e-300):.3e},{s10[2]/(s10[0]+1e-300):.3e}) | "
                    f"({sh[1]/(sh[0]+1e-300):.3e},{sh[2]/(sh[0]+1e-300):.3e}) | {P:2d}"
                )
                csv_rows.append({
                    "model": "ModelB_10var_3gen", "kappa": kap2, "n_steps": 100000, "period": P,
                    "norm_a": na, "norm_5": n5, "norm_10": n10, "norm_h": nh,
                    "y21_5": s5[1] / (s5[0] + 1e-300), "y31_5": s5[2] / (s5[0] + 1e-300),
                    "y21_10": s10[1] / (s10[0] + 1e-300), "y31_10": s10[2] / (s10[0] + 1e-300),
                    "ckm12_deg": 0.0,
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
