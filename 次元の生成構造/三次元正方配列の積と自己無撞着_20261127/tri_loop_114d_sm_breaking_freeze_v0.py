#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Verification Z4: 114D SU(5) -> SM (SU(3)_C x SU(2)_L x U(1)_Y) Breaking,
Exact 8-Sector Closure (a3, a2, a1; Y_dc, Y_L, Y_Q, Y_uc, Y_ec),
and Simultaneous Freeze-out of 5 SM Fermion Sectors + CKM Angle.

Decompositions inside 114D:
  su(5) [24] = su(3)_C [8] + su(2)_L [3] + u(1)_Y [1] + X,Y leptoquarks [12]
  5     [5]  = d^c (3, 1) [3] + L (1, 2) [2]
  10    [10] = Q (3, 2) [6] + u^c (3bar, 1) [3] + e^c (1, 1) [1]

Zero random numbers.
Usage: /usr/bin/python3 tri_loop_114d_sm_breaking_freeze_v0.py
"""
import math
import pathlib
import time
from fractions import Fraction
import numpy as np

from hexagon_exp6_54d_kappa_v0 import tri
from tri_loop_114d_su5_5_10_yukawa_map_v0 import (
    build_su5_reps,
    build_114_basis,
    build_5_10_10_tensor,
)

HERE = pathlib.Path(__file__).resolve().parent
OUT = HERE / "results" / "tri_loop_114d_sm_breaking_freeze_v0.txt"
lines = []


def log(s=""):
    print(s, flush=True)
    lines.append(str(s))


def build_sm_aligned_su5_generators():
    """
    Build 24 anti-Hermitian su(5) generators explicitly aligned with SM subgroup:
      0..7  : su(3)_C on indices {0,1,2}
      8..10 : su(2)_L on indices {3,4}
      11    : u(1)_Y = i / sqrt(60) * diag(-2,-2,-2, 3, 3)  [Tr(T^2) = -1/2]
      12..23: X,Y leptoquarks mixing {0,1,2} <-> {3,4} (6 pairs x 2 = 12)
    All satisfy Tr(T^a T^b) = -1/2 delta_{ab}.
    """
    gens = []

    def off_pair(i, j):
        M1 = np.zeros((5, 5), dtype=complex)
        M1[i, j] = 0.5
        M1[j, i] = -0.5
        M2 = np.zeros((5, 5), dtype=complex)
        M2[i, j] = 0.5j
        M2[j, i] = 0.5j
        return M1, M2

    # su(3)_C on {0,1,2}: 3 off-diag pairs (6) + 2 Cartans = 8
    for i, j in [(0, 1), (0, 2), (1, 2)]:
        gens.extend(off_pair(i, j))
    C1 = np.diag([0.5j, -0.5j, 0.0, 0.0, 0.0])
    C2 = np.diag([1j, 1j, -2j, 0.0, 0.0]) / math.sqrt(12.0)
    gens.extend([C1, C2])

    # su(2)_L on {3,4}: 1 off-diag pair (2) + 1 Cartan = 3
    gens.extend(off_pair(3, 4))
    C3 = np.diag([0.0, 0.0, 0.0, 0.5j, -0.5j])
    gens.append(C3)

    # u(1)_Y: diag(-2,-2,-2,3,3) * i / sqrt(60)  -> Tr(M^2) = -(12+18)/60 = -1/2
    CY = np.diag([-2j, -2j, -2j, 3j, 3j]) / math.sqrt(60.0)
    gens.append(CY)

    # X,Y leptoquarks: i in {0,1,2}, j in {3,4} -> 6 pairs = 12
    for i in range(3):
        for j in (3, 4):
            gens.extend(off_pair(i, j))

    assert len(gens) == 24
    # Verify orthonormality Tr(T^a T^b) = -1/2 delta_ab
    Gmat = np.array([[-2.0 * np.real(np.trace(a @ b)) for b in gens] for a in gens])
    assert np.linalg.norm(Gmat - np.eye(24)) < 1e-13
    return gens


def realify(M):
    n = M.shape[0]
    R = np.zeros((2 * n, 2 * n))
    R[:n, :n] = M.real
    R[:n, n:] = -M.imag
    R[n:, :n] = M.imag
    R[n:, n:] = M.real
    return R


def main():
    t0 = time.time()
    log("=" * 98)
    log("Verification Z4: 114D SU(5) -> SM Breaking, 5-Sector Exact Map & Simultaneous Freeze-out")
    log("=" * 98)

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

    # Classify the 10 pairs into SM irreps:
    #   u^c (3bar, 1): pairs inside {0,1,2} -> (0,1),(0,2),(1,2) [3]
    #   Q   (3, 2)   : pairs mixing {0,1,2} x {3,4} -> 6 pairs [6]
    #   e^c (1, 1)   : pair (3,4) [1]
    uc_idx = [k for k, (i, j) in enumerate(pairs) if i < 3 and j < 3]
    Q_idx  = [k for k, (i, j) in enumerate(pairs) if i < 3 and j >= 3]
    ec_idx = [k for k, (i, j) in enumerate(pairs) if i >= 3 and j >= 3]
    assert len(uc_idx) == 3 and len(Q_idx) == 6 and len(ec_idx) == 1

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

    # Verify SM block-diagonality of generators 0..11 on 5 and 10
    dc_5 = [0, 1, 2]
    L_5 = [3, 4]
    def sub_proj_real(n_complex, idxs):
        P = np.zeros((2 * n_complex, 2 * n_complex))
        for k in idxs:
            P[k, k] = 1.0
            P[n_complex + k, n_complex + k] = 1.0
        return P

    P_dc = sub_proj_real(5, dc_5)
    P_L  = sub_proj_real(5, L_5)
    P_Q  = sub_proj_real(10, Q_idx)
    P_uc = sub_proj_real(10, uc_idx)
    P_ec = sub_proj_real(10, ec_idx)

    # Check commutation of projectors with SM generators (0..11)
    comm_err = 0.0
    for g in range(12):
        for P in (P_dc, P_L):
            comm_err = max(comm_err, np.linalg.norm(R10[g] @ P - P @ R10[g]))
        for P in (P_Q, P_uc, P_ec):
            comm_err = max(comm_err, np.linalg.norm(R20[g] @ P - P @ R20[g]))
    log(f"    SM projector commutation err with su(3)+su(2)+u(1) = {comm_err:.2e}")

    # =========================================================================
    # PART A: Exact SM-broken (x = 0) 8-sector tensor construction & closure test
    # =========================================================================
    log("\n[PART A] Exact SM-broken (x=0) 114D map on (a3, a2; Y_dc, Y_L, Y_Q, Y_uc, Y_ec):")
    # Note: u(1)_Y is abelian -> f_{a1,a1,a1} = 0, so gauge block only has a3 (0..7) and a2 (8..10).
    # However, u(1)_Y STILL couples to matter (g=11)! Wait: does u(1)_Y have an independent coupling y_1 or
    # does each SM matter sector couple with its own Y_sector to su(3), su(2), AND u(1)_Y?
    # Let's check! In SU(5)-broken phase where X,Y (12..23) = 0, a single matter sector (e.g. Q) couples to
    # su(3) [g=0..7], su(2) [g=8..10], and u(1)_Y [g=11] — and those 3 couplings can renormalize DIFFERENTLY!
    # Let's test directly with full 114D Tri!

    # Compute exact Casimirs of each of the 5 SM fermion sectors under su(3), su(2), u(1)_Y
    def sector_casimir(R_list, P_sec, g_range, dim_c):
        S = sum((P_sec @ R_list[g] @ P_sec) @ (P_sec @ R_list[g] @ P_sec) for g in g_range)
        # On the projected subspace (2*dim_c dims), -S = C2 * P_sec
        return float(-np.trace(S) / (2.0 * dim_c))

    sm_sectors = [
        ("d^c (3,1)_-1/3", R10, P_dc, 3),
        ("L   (1,2)_+1/2", R10, P_L,  2),
        ("Q   (3,2)_+1/6", R20, P_Q,  6),
        ("u^c (3b,1)_-2/3",R20, P_uc, 3),
        ("e^c (1,1)_+1",   R20, P_ec, 1),
    ]
    log(f"    {'SM Sector':>16s} | {'C2(SU3)':>8s} | {'C2(SU2)':>8s} | {'C2(U1Y)':>8s} | {'Sum C2':>8s}")
    for name, Rl, Ps, dc in sm_sectors:
        c3 = sector_casimir(Rl, Ps, range(0, 8), dc)
        c2 = sector_casimir(Rl, Ps, range(8, 11), dc)
        c1 = sector_casimir(Rl, Ps, range(11, 12), dc)
        log(f"    {name:>16s} | {c3:8.4f} | {c2:8.4f} | {c1:8.4f} | {c3+c2+c1:8.4f}")

    # Now build a 114D tensor T_SM with:
    #   gauge: a3 on su(3), a2 on su(2), x_XY on X,Y leptoquarks
    #   matter: diagonal 3-gen matrices Y_dc, Y_L, Y_Q, Y_uc, Y_ec coupling to su(3)+su(2)+u(1)
    # Wait: first check closure when X,Y = 0 and matter couples to (su(3), su(2), u(1)) with separate couplings!
    J10 = np.zeros((10, 10)); J10[:5, 5:] = -np.eye(5); J10[5:, :5] = np.eye(5)
    J20 = np.zeros((20, 20)); J20[:10, 10:] = -np.eye(10); J20[10:, :10] = np.eye(10)

    def make_T_114_SM(a3, a2, a_XY, Y_dc, Y_L, Y_Q, Y_uc, Y_ec, g_scale_matter=(1.0, 1.0, 1.0, 1.0)):
        """
        g_scale_matter = (s3, s2, s1, sXY) scales the coupling of matter to su(3), su(2), u(1), and X,Y.
        When a3=a2=a_XY=a and s3=s2=s1=sXY=1 and Y_dc=Y_L=Y5, Y_Q=Y_uc=Y_ec=Y10, this equals exact SU(5) T(a,Y5,Y10).
        """
        T = np.zeros((114, 114, 114))
        # Gauge block: su(3) = 0..7, su(2) = 8..10, X,Y = 12..23 (and cross terms f_{SM, XY, XY})
        # Mask f: entries involving any index >= 12 get a_XY; purely in 0..7 get a3; purely in 8..10 get a2.
        for a in range(24):
            for b in range(24):
                for c in range(24):
                    val = f[a, b, c]
                    if val == 0.0:
                        continue
                    if a < 8 and b < 8 and c < 8:
                        T[a, b, c] = a3 * val
                    elif 8 <= a < 11 and 8 <= b < 11 and 8 <= c < 11:
                        T[a, b, c] = a2 * val
                    else:
                        T[a, b, c] = a_XY * val

        s3, s2, s1, sXY = g_scale_matter
        def g_fac(g):
            if g < 8: return s3
            if g < 11: return s2
            if g == 11: return s1
            return sXY

        # 5+5bar matter block (indices 24..53): split into d^c and L on g < 12, and average (Y_dc+Y_L)/2 on X,Y
        for c in range(3):
            oc = 24 + 10 * c
            for d in range(3):
                od = 24 + 10 * d
                for g in range(24):
                    gf = g_fac(g)
                    if gf == 0.0:
                        continue
                    if g < 12:
                        M_dc = -(Y_dc[c, d].real * (P_dc @ R10[g] @ P_dc) + Y_dc[c, d].imag * (P_dc @ J10 @ R10[g] @ P_dc))
                        M_L  = -(Y_L[c, d].real  * (P_L  @ R10[g] @ P_L)  + Y_L[c, d].imag  * (P_L  @ J10 @ R10[g] @ P_L))
                        M = gf * (M_dc + M_L)
                    else:
                        # X,Y connects d^c <-> L
                        Y_avg = 0.5 * (Y_dc[c, d] + Y_L[c, d])
                        M = -gf * (Y_avg.real * R10[g] + Y_avg.imag * (J10 @ R10[g]))
                    if np.any(M):
                        T[g, oc:oc + 10, od:od + 10] = M
                        T[oc:oc + 10, od:od + 10, g] = M
                        T[oc:oc + 10, g, od:od + 10] = -M

        # 10+10bar matter block (indices 54..113)
        for c in range(3):
            oc = 54 + 20 * c
            for d in range(3):
                od = 54 + 20 * d
                for g in range(24):
                    gf = g_fac(g)
                    if gf == 0.0:
                        continue
                    if g < 12:
                        M_Q  = -(Y_Q[c, d].real  * (P_Q  @ R20[g] @ P_Q)  + Y_Q[c, d].imag  * (P_Q  @ J20 @ R20[g] @ P_Q))
                        M_uc = -(Y_uc[c, d].real * (P_uc @ R20[g] @ P_uc) + Y_uc[c, d].imag * (P_uc @ J20 @ R20[g] @ P_uc))
                        M_ec = -(Y_ec[c, d].real * (P_ec @ R20[g] @ P_ec) + Y_ec[c, d].imag * (P_ec @ J20 @ R20[g] @ P_ec))
                        M = gf * (M_Q + M_uc + M_ec)
                    else:
                        Y_avg = (Y_Q[c, d] + Y_uc[c, d] + Y_ec[c, d]) / 3.0
                        M = -gf * (Y_avg.real * R20[g] + Y_avg.imag * (J20 @ R20[g]))
                    if np.any(M):
                        T[g, oc:oc + 20, od:od + 20] = M
                        T[oc:oc + 20, od:od + 20, g] = M
                        T[oc:oc + 20, g, od:od + 20] = -M
        return T

    # Measure exact SM-broken (sXY=0, a_XY=0) sector projections for each of the 5 sectors!
    def extract_SM_5sectors(T):
        """Extract 3x3 Hermitian matrices (Y_dc, Y_L, Y_Q, Y_uc, Y_ec) projected onto SM gauge generators 0..11,
        and separate gauge couplings (a3, a2) and matter-U(1)_Y vs non-abelian norms."""
        # Gauge projections
        nf3 = np.sum(f[:8, :8, :8] ** 2)       # 8 * 3 = 24
        nf2 = np.sum(f[8:11, 8:11, 8:11] ** 2) # 3 * 2 = 6
        a3 = float(np.sum(T[:8, :8, :8] * f[:8, :8, :8]) / nf3)
        a2 = float(np.sum(T[8:11, 8:11, 8:11] * f[8:11, 8:11, 8:11]) / nf2)

        def proj_mat(offset, dim_r, R_list, J_mat, P_sec, g_range):
            nrm = sum(np.sum((P_sec @ R_list[g] @ P_sec) ** 2) for g in g_range)
            if nrm < 1e-12:
                return np.zeros((3, 3), dtype=complex), 0.0
            Y = np.zeros((3, 3), dtype=complex)
            for c in range(3):
                oc = offset + dim_r * c
                for d in range(3):
                    od = offset + dim_r * d
                    sr = 0.0
                    si = 0.0
                    for g in g_range:
                        blk = T[g, oc:oc + dim_r, od:od + dim_r]
                        Rg = P_sec @ R_list[g] @ P_sec
                        sr += -np.sum(blk * Rg)
                        si += -np.sum(blk * (J_mat @ Rg))
                    Y[c, d] = (sr + 1j * si) / nrm
            return Y, nrm

        # Project each sector onto its dominant gauge group (and total SM 0..11)
        Y_dc, _ = proj_mat(24, 10, R10, J10, P_dc, range(0, 12))
        Y_L,  _ = proj_mat(24, 10, R10, J10, P_L,  range(0, 12))
        Y_Q,  _ = proj_mat(54, 20, R20, J20, P_Q,  range(0, 12))
        Y_uc, _ = proj_mat(54, 20, R20, J20, P_uc, range(0, 12))
        Y_ec, _ = proj_mat(54, 20, R20, J20, P_ec, range(0, 12))
        return a3, a2, Y_dc, Y_L, Y_Q, Y_uc, Y_ec

    # Check exact single-step Tri response of each SM sector in pure SM-broken phase (a_XY = 0, sXY = 0)!
    log("\n    --- Exact SM-broken (X,Y = 0) self-cubic & gauge-driven coefficients per sector ---")
    I1 = np.diag([1.0, 0.0, 0.0]).astype(complex)
    Z3 = np.zeros((3, 3), dtype=complex)
    for sec_name, args_only, args_with_g in [
        ("d^c (3,1)_-1/3", (0, 0, 0, I1, Z3, Z3, Z3, Z3), (1, 1, 0, I1, Z3, Z3, Z3, Z3)),
        ("L   (1,2)_+1/2", (0, 0, 0, Z3, I1, Z3, Z3, Z3), (1, 1, 0, Z3, I1, Z3, Z3, Z3)),
        ("Q   (3,2)_+1/6", (0, 0, 0, Z3, Z3, I1, Z3, Z3), (1, 1, 0, Z3, Z3, I1, Z3, Z3)),
        ("u^c (3b,1)_-2/3",(0, 0, 0, Z3, Z3, Z3, I1, Z3), (1, 1, 0, Z3, Z3, Z3, I1, Z3)),
        ("e^c (1,1)_+1",   (0, 0, 0, Z3, Z3, Z3, Z3, I1), (1, 1, 0, Z3, Z3, Z3, Z3, I1)),
    ]:
        T_self = make_T_114_SM(*args_only, g_scale_matter=(1.0, 1.0, 1.0, 0.0))
        T_both = make_T_114_SM(*args_with_g, g_scale_matter=(1.0, 1.0, 1.0, 0.0))
        Tr_s = tri(T_self)
        Tr_b = tri(T_both)
        # Extract on SU(3), SU(2), U(1) separately
        res_s = extract_SM_5sectors(Tr_s)
        res_b = extract_SM_5sectors(Tr_b)
        idx_map = {"d^c": 2, "L": 3, "Q": 4, "u^c": 5, "e^c": 6}
        key = sec_name.split()[0]
        y_self = res_s[idx_map[key]][0, 0].real
        y_gauge = res_b[idx_map[key]][0, 0].real - y_self
        a3_back = res_s[0]
        a2_back = res_s[1]
        log(
            f"    {sec_name:>16s} | gauge-drive (a*Y^2) = {y_gauge:+.6f} | self-cubic (Y^3) = {y_self:+.6f} | "
            f"back-react (a3',a2') = ({a3_back:+.4f}, {a2_back:+.4f})"
        )

    # =========================================================================
    # PART B: Full 114D Direct Tri Evolution: SU(5) Phase -> SM Breaking at n_break!
    # =========================================================================
    log("\n[PART B] Full 114D Direct Tri Evolution: SU(5) phase (n=1..12) -> SM Breaking (X,Y=0) at n=12 -> Freeze-out:")
    # Start in SU(5)-symmetric 114D with BOTH 5 and 10 active + T_yuk (h_0 = 0.05) + CKM angle 20 deg!
    # Wait: first run pure 10-dominated vs 5-dominated? Let's test BOTH:
    #   Run 1: 5 + 10 + T_yuk (with initial CKM = 20 deg), break SU(5) -> SM at n_break = 12 (zero out X,Y slots 12..23)
    #   Run 2: Pure 10 crystal (a, Y10) with SU(5) -> SM breaking at n_break = 15 (observe Q, u^c, e^c split!)

    # Build T_yuk in this SM-aligned basis (same formula, pairs unchanged!)
    B51010 = build_5_10_10_tensor(pairs)
    T_yuk = np.zeros((114, 114, 114))
    eps3 = [(0, 1, 2, 1.0), (1, 2, 0, 1.0), (2, 0, 1, 1.0),
            (0, 2, 1, -1.0), (2, 1, 0, -1.0), (1, 0, 2, -1.0)]
    for c, d, e, sgn in eps3:
        o5 = 24 + 10 * c
        o10d = 54 + 20 * d
        o10e = 54 + 20 * e
        T_yuk[o5:o5 + 10, o10d:o10d + 20, o10e:o10e + 20] += sgn * B51010
        T_yuk[o10d:o10d + 20, o10e:o10e + 20, o5:o5 + 10] += sgn * B51010.transpose(1, 2, 0)
        T_yuk[o10e:o10e + 20, o5:o5 + 10, o10d:o10d + 20] += sgn * B51010.transpose(2, 0, 1)
    n_yuk = float(np.sum(T_yuk ** 2))

    # Helper to compute sorted singular/eigen ratios y2/y1, y3/y1 and norm of a 3x3 Hermitian matrix
    def eig_ratios(Y):
        w, v = np.linalg.eigh(Y)
        idx = np.argsort(np.abs(w))[::-1]
        ev = np.abs(w[idx])
        v = v[:, idx]
        nrm = float(np.linalg.norm(ev))
        if ev[0] < 1e-15:
            return 0.0, 0.0, 0.0, v
        return ev[1] / ev[0], ev[2] / ev[0], nrm, v

    # Zero out all X,Y gauge indices (12..23) in tensor T
    def break_to_SM(T):
        Tb = T.copy()
        Tb[12:24, :, :] = 0.0
        Tb[:, 12:24, :] = 0.0
        Tb[:, :, 12:24] = 0.0
        return Tb / np.linalg.norm(Tb)

    # --- Run 1: Pure 10 crystal (a < 0, Y10 > 0) -> SM breaking at n_break = 15 (kappa = 0.15) ---
    log("\n    --- Run 1: 114D Pure-10 Sector (Q, u^c, e^c) with SU(5) -> SM breaking at n=15 (kappa=0.15) ---")
    Y10_0 = np.diag([1.0, 0.70, 0.30]).astype(complex)
    T = make_T_114_SM(-0.5, -0.5, -0.5, Z3, Z3, Y10_0, Y10_0, Y10_0)
    T /= np.linalg.norm(T)
    log(f"    {'n':>3} | {'a3':>7} | {'a2':>7} | {'Q (y2/y1, y3/y1)':>19} | {'u^c (y2/y1, y3/y1)':>19} | {'e^c (y2/y1, y3/y1)':>19} | {'norms (Q,uc,ec)'}")
    for n in range(1, 51):
        if n == 16:
            T = break_to_SM(T)
            log("    --- [SU(5) -> SU(3)_C x SU(2)_L x U(1)_Y BREAKING: X,Y = 0] ---")
        Tr = tri(T)
        T = 0.85 * T + 0.15 * (Tr / np.linalg.norm(Tr))
        T /= np.linalg.norm(T)
        if n in (1, 10, 15, 16, 20, 30, 40, 50):
            a3, a2, _, _, YQ, Yuc, Yec = extract_SM_5sectors(T)
            q2, q3, nQ, _ = eig_ratios(YQ)
            u2, u3, nu, _ = eig_ratios(Yuc)
            e2, e3, ne, _ = eig_ratios(Yec)
            log(
                f"    {n:3d} | {a3:+7.4f} | {a2:+7.4f} | ({q2:.3e},{q3:.3e}) | ({u2:.3e},{u3:.3e}) | "
                f"({e2:.3e},{e3:.3e}) | ({nQ:.4f},{nu:.4f},{ne:.4f})"
            )

    # --- Run 2: Full 114D (5 + 10 + T_yuk, initial CKM = 20 deg) -> SM breaking at n_break = 10 (kappa = 0.20) ---
    log("\n    --- Run 2: Full 114D (5 + 10 + T_yuk, CKM0=20 deg) with SU(5) -> SM breaking at n=10 (kappa=0.20) ---")
    th0 = math.radians(20.0)
    U0 = np.array([
        [math.cos(th0), math.sin(th0), 0.0],
        [-math.sin(th0), math.cos(th0), 0.0],
        [0.0, 0.0, 1.0],
    ], dtype=complex)
    Y5_0  = 0.30 * np.diag([1.0, 0.70, 0.30]).astype(complex)
    Y10_0 = 0.30 * (U0 @ np.diag([1.0, 0.70, 0.30]).astype(complex) @ U0.T.conj())
    T = make_T_114_SM(-0.20, -0.20, -0.20, Y5_0, Y5_0, Y10_0, Y10_0, Y10_0) + 0.05 * T_yuk
    T /= np.linalg.norm(T)
    log(f"    {'n':>3} | {'|h|':>6} | {'d^c y2/y1':>9} | {'L y2/y1':>9} | {'Q y2/y1':>9} | {'u^c y2/y1':>9} | {'e^c y2/y1':>9} | {'CKM(Q,dc)':>9}")
    for n in range(1, 41):
        if n == 11:
            T = break_to_SM(T)
            log("    --- [SU(5) -> SU(3)_C x SU(2)_L x U(1)_Y BREAKING: X,Y = 0] ---")
        Tr = tri(T)
        T = 0.80 * T + 0.20 * (Tr / np.linalg.norm(Tr))
        T /= np.linalg.norm(T)
        if n in (1, 5, 10, 11, 15, 20, 30, 40):
            a3, a2, Ydc, YL, YQ, Yuc, Yec = extract_SM_5sectors(T)
            hc = math.sqrt(n_yuk) * abs(float(np.sum(T * T_yuk) / n_yuk))
            d2, _, _, vdc = eig_ratios(Ydc)
            l2, _, _, _   = eig_ratios(YL)
            q2, _, _, vQ  = eig_ratios(YQ)
            u2, _, _, _   = eig_ratios(Yuc)
            e2, _, _, _   = eig_ratios(Yec)
            Vckm = np.abs(vQ.T.conj() @ vdc)
            ang = math.degrees(math.asin(min(1.0, Vckm[0, 1])))
            log(
                f"    {n:3d} | {hc:6.4f} | {d2:9.3e} | {l2:9.3e} | {q2:9.3e} | {u2:9.3e} | {e2:9.3e} | {ang:9.4f}"
            )

    log(f"\nElapsed: {time.time() - t0:.2f} s")
    OUT.write_text("\n".join(lines) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
