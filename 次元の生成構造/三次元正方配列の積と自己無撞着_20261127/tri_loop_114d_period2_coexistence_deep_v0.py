#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Deep Dive into the Single-Layer 114D Period-2 Coexistence Attractor COEXIST_4(P=2):
  [1] Exact kappa window [k_min, k_max] in [0.50, 0.68], sign-flip mechanism on even/odd steps,
      and Floquet multipliers (Jacobian of G_kappa^2) on the 4-var slice (a, y5, y10, h).
  [2] Full 114D direct Tri test releasing all 3 generations + non-commuting CKM angle (20 deg)
      at kappa = 0.6408 (Part XI triple-lock center) with T_yuk (n = 120 steps):
      Do (a, Y5, Y10, h) stay finite together, and what happens to 3-gen ratios & CKM angle?
  [3] Full 114D direct Tri test with SU(5) -> SM breaking (X, Y = 0) at kappa = 0.6408:
      Do colored (d^c, Q, u^c) and colorless (L, e^c) sectors survive together in Period-2?
  [4] 122D 7-var exact polynomial check (aG, aF, y5, y10, z5, z10, h) at kappa in [0.55, 0.68]:
      Does the Period-2 window also stabilize full 7-component coexistence with su(3)_F?

Zero random numbers, zero new normalizations.
Saves:
  results/tri_loop_114d_period2_coexistence_deep_v0.txt
  results/tri_loop_114d_period2_coexistence_deep_v0.csv

Usage: /usr/bin/python3 tri_loop_114d_period2_coexistence_deep_v0.py
"""
import csv
import math
import pathlib
import time
import numpy as np

from hexagon_exp6_54d_kappa_v0 import tri
from tri_loop_114d_su5_5_10_yukawa_map_v0 import build_5_10_10_tensor
from tri_loop_114d_sm_breaking_freeze_v0 import build_sm_aligned_su5_generators, realify

HERE = pathlib.Path(__file__).resolve().parent
OUT_TXT = HERE / "results" / "tri_loop_114d_period2_coexistence_deep_v0.txt"
OUT_CSV = HERE / "results" / "tri_loop_114d_period2_coexistence_deep_v0.csv"
lines = []


def log(s=""):
    print(s, flush=True)
    lines.append(str(s))


NORMS4 = np.array([120.0, 216.0, 648.0, 2160.0])
SQ4 = np.sqrt(NORMS4)


def tri4_ortho(u):
    a, y5, y10, h = u / SQ4
    vp = np.array([
        -2.5 * a**3 - 1.5 * y5**3 - 4.5 * y10**3,
        -2.5 * a * y5**2 + 0.1 * y5**3 - 12.0 * y10 * h**2,
        -2.5 * a * y10**2 - 4.0 * y5 * h**2 - 1.1 * y10**3 - 8.0 * y10 * h**2,
        -2.4 * y5 * y10 * h - 2.4 * y10**2 * h,
    ])
    return SQ4 * vp


def step_G4(u, kap):
    tu = tri4_ortho(u)
    un = (1.0 - kap) * u + kap * (tu / float(np.linalg.norm(tu)))
    return un / float(np.linalg.norm(un))


NORMS7 = np.array([120.0, 24.0, 216.0, 648.0, 120.0, 240.0, 2160.0])
SQ7 = np.sqrt(NORMS7)


def tri7_ortho(u):
    aG, aF, y5, y10, z5, z10, h = u / SQ7
    vp = np.array([
        -2.5 * aG**3 - 1.5 * y5**3 - 4.5 * y10**3,
        -1.5 * aF**3 - 2.5 * z5**3 - 5.0 * z10**3,
        -2.5 * aG * y5**2 + 0.1 * y5**3 - (4.0 / 3.0) * y5 * z5**2 - 12.0 * y10 * h**2,
        -2.5 * aG * y10**2 - 1.1 * y10**3 - (4.0 / 3.0) * y10 * z10**2 - (4.0 * y5 + 8.0 * y10) * h**2,
        -1.5 * aF * z5**2 + (1.0 / 6.0) * z5**3 - 2.4 * y5**2 * z5 - 12.0 * z10 * h**2,
        -1.5 * aF * z10**2 + (1.0 / 6.0) * z10**3 - 3.6 * y10**2 * z10 - (6.0 * z5 + 6.0 * z10) * h**2,
        -2.4 * y10 * (y5 + y10) * h - (2.0 / 3.0) * z10 * (2.0 * z5 + z10) * h,
    ])
    return SQ7 * vp


def main():
    t0 = time.time()
    log("=" * 104)
    log("Deep Dive: Single-Layer 114D Period-2 Coexistence Attractor COEXIST_4(P=2)")
    log("=" * 104)

    # =========================================================================
    # [1] Exact kappa window, even/odd sign-flip structure, and Floquet multipliers
    # =========================================================================
    log("\n[1] 4-var COEXIST_4(P=2) exact window, even/odd sign structure & Floquet multipliers (n=30,000):")
    u0 = np.array([-0.35, 0.60, 0.60, 0.35], dtype=float)
    u0 /= float(np.linalg.norm(u0))
    kaps_1 = [0.50, 0.52, 0.54, 0.55, 0.56, 0.58, 0.60, 0.62, 0.6408, 0.655, 0.660, 0.665, 0.666, 0.667, 0.670]
    log(f"    {'kappa':>7} | {'u_even (a, 5, 10, h)':>32} | {'u_odd  (a, 5, 10, h)':>32} | {'max|Floquet|':>12} | {'phase'}")
    for kap in kaps_1:
        u = u0.copy()
        for _ in range(30000):
            u = step_G4(u, kap)
        ue = u.copy()
        uo = step_G4(ue, kap)
        # Compute tangent Floquet multipliers of G_kap^2 at ue
        eps = 1e-7
        J = np.zeros((4, 4))
        for j in range(4):
            du = np.zeros(4); du[j] = eps
            f_p = step_G4(step_G4(ue + du, kap), kap)
            f_m = step_G4(step_G4(ue - du, kap), kap)
            J[:, j] = (f_p - f_m) / (2 * eps)
        P = np.eye(4) - np.outer(ue, ue)
        eigs = np.linalg.eigvals(P @ J @ P)
        te = np.delete(eigs, np.argmin(np.abs(eigs)))
        max_fl = float(np.max(np.abs(te)))
        is_p2 = float(np.linalg.norm(step_G4(uo, kap) - ue)) < 1e-8
        alive4 = min(abs(ue[1]), abs(ue[2]), abs(ue[3])) > 1e-4
        if alive4 and is_p2:
            ph = "COEXIST_4(P=2)"
        elif abs(ue[1]) > 1e-4 and abs(ue[2]) < 1e-4:
            ph = "ONLY_5"
        elif max(abs(ue[1]), abs(ue[2]), abs(ue[3])) < 1e-4:
            ph = "PURE_GAUGE"
        else:
            ph = "OTHER"
        se = f"({ue[0]:+.3f},{ue[1]:+.3f},{ue[2]:+.3f},{ue[3]:+.3f})"
        so = f"({uo[0]:+.3f},{uo[1]:+.3f},{uo[2]:+.3f},{uo[3]:+.3f})"
        log(f"    {kap:7.4f} | {se:>32} | {so:>32} | {max_fl:12.6f} | {ph}")

    # =========================================================================
    # [2] Full 114D direct Tri: release 3 generations + non-commuting CKM at kappa = 0.6408
    # =========================================================================
    log("\n[2] Full 114D Direct Tri: Releasing 3 Generations + CKM (20 deg) at kappa = 0.6408 (n = 100):")
    gens_sm = build_sm_aligned_su5_generators()
    f_sm = np.zeros((24, 24, 24))
    for a in range(24):
        for b in range(24):
            C = gens_sm[a] @ gens_sm[b] - gens_sm[b] @ gens_sm[a]
            for c in range(24):
                f_sm[a, b, c] = -2.0 * np.real(np.trace(C @ gens_sm[c]))
    R10_sm = [realify(g) for g in gens_sm]
    pairs = [(i, j) for i in range(5) for j in range(i + 1, 5)]
    idx_p = {p: k for k, p in enumerate(pairs)}
    uc_idx = [k for k, (i, j) in enumerate(pairs) if i < 3 and j < 3]
    Q_idx  = [k for k, (i, j) in enumerate(pairs) if i < 3 and j >= 3]
    ec_idx = [k for k, (i, j) in enumerate(pairs) if i >= 3 and j >= 3]
    G10_sm = []
    for g in gens_sm:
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
        G10_sm.append(M)
    R20_sm = [realify(M) for M in G10_sm]
    J10 = np.zeros((10, 10)); J10[:5, 5:] = -np.eye(5); J10[5:, :5] = np.eye(5)
    J20 = np.zeros((20, 20)); J20[:10, 10:] = -np.eye(10); J20[10:, :10] = np.eye(10)

    def sub_P(nc, idxs):
        P = np.zeros((2 * nc, 2 * nc))
        for k in idxs:
            P[k, k] = 1.0; P[nc + k, nc + k] = 1.0
        return P
    P_dc, P_L = sub_P(5, [0, 1, 2]), sub_P(5, [3, 4])
    P_Q, P_uc, P_ec = sub_P(10, Q_idx), sub_P(10, uc_idx), sub_P(10, ec_idx)

    B51010 = build_5_10_10_tensor(pairs)
    T_yuk = np.zeros((114, 114, 114))
    eps3 = [(0, 1, 2, 1.0), (1, 2, 0, 1.0), (2, 0, 1, 1.0),
            (0, 2, 1, -1.0), (2, 1, 0, -1.0), (1, 0, 2, -1.0)]
    for c, d, e, sgn in eps3:
        o5, o10d, o10e = 24 + 10 * c, 54 + 20 * d, 54 + 20 * e
        T_yuk[o5:o5 + 10, o10d:o10d + 20, o10e:o10e + 20] += sgn * B51010
        T_yuk[o10d:o10d + 20, o10e:o10e + 20, o5:o5 + 10] += sgn * B51010.transpose(1, 2, 0)
        T_yuk[o10e:o10e + 20, o5:o5 + 10, o10d:o10d + 20] += sgn * B51010.transpose(2, 0, 1)
    n_yuk = float(np.sum(T_yuk ** 2))

    def make_T_114(a, Y5, Y10):
        T = np.zeros((114, 114, 114))
        T[:24, :24, :24] = a * f_sm
        for c in range(3):
            oc5, oc10 = 24 + 10 * c, 54 + 20 * c
            for d in range(3):
                od5, od10 = 24 + 10 * d, 54 + 20 * d
                if abs(Y5[c, d]) > 0:
                    for g in range(24):
                        M = -(Y5[c, d].real * R10_sm[g] + Y5[c, d].imag * (J10 @ R10_sm[g]))
                        T[g, oc5:oc5 + 10, od5:od5 + 10] = M
                        T[oc5:oc5 + 10, od5:od5 + 10, g] = M
                        T[oc5:oc5 + 10, g, od5:od5 + 10] = -M
                if abs(Y10[c, d]) > 0:
                    for g in range(24):
                        M = -(Y10[c, d].real * R20_sm[g] + Y10[c, d].imag * (J20 @ R20_sm[g]))
                        T[g, oc10:oc10 + 20, od10:od10 + 20] = M
                        T[oc10:oc10 + 20, od10:od10 + 20, g] = M
                        T[oc10:oc10 + 20, g, od10:od10 + 20] = -M
        return T

    nR10_all = sum(np.sum(R * R) for R in R10_sm)
    nR20_all = sum(np.sum(R * R) for R in R20_sm)
    nf_all = float(np.sum(f_sm ** 2))

    def extract_full(T):
        a = float(np.sum(T[:24, :24, :24] * f_sm) / nf_all)
        Y5 = np.zeros((3, 3), dtype=complex)
        Y10 = np.zeros((3, 3), dtype=complex)
        for c in range(3):
            oc5, oc10 = 24 + 10 * c, 54 + 20 * c
            for d in range(3):
                od5, od10 = 24 + 10 * d, 54 + 20 * d
                sr5 = si5 = sr10 = si10 = 0.0
                for g in range(24):
                    b5 = T[g, oc5:oc5 + 10, od5:od5 + 10]
                    sr5 += -np.sum(b5 * R10_sm[g])
                    si5 += -np.sum(b5 * (J10 @ R10_sm[g]))
                    b10 = T[g, oc10:oc10 + 20, od10:od10 + 20]
                    sr10 += -np.sum(b10 * R20_sm[g])
                    si10 += -np.sum(b10 * (J20 @ R20_sm[g]))
                Y5[c, d] = (sr5 + 1j * si5) / nR10_all
                Y10[c, d] = (sr10 + 1j * si10) / nR20_all
        h = float(np.sum(T * T_yuk) / n_yuk)
        return a, Y5, Y10, h

    def er(Y):
        w, v = np.linalg.eigh(Y)
        idx = np.argsort(np.abs(w))[::-1]
        ev = np.abs(w[idx]); v = v[:, idx]
        return ev[1] / (ev[0] + 1e-300), ev[2] / (ev[0] + 1e-300), float(np.linalg.norm(ev)), v

    # Start right near the COEXIST_4(P=2) attractor at kappa=0.6408 with 3-gen split (1, 0.9, 0.8) + CKM 20 deg!
    kap = 0.6408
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
    T = make_T_114(a0, Y5_init, Y10_init) + h0 * T_yuk
    T /= float(np.linalg.norm(T))

    csv_rows = []
    log(f"    {'n':>4} | {'||a||':>6} {'||5||':>6} {'||10||':>6} {'||h||':>6} | {'[5] y2/y1, y3/y1':>19} | {'[10] y2/y1, y3/y1':>19} | {'CKM12(deg)':>10}")
    for n in range(1, 101):
        Tr = tri(T)
        T = (1.0 - kap) * T + kap * (Tr / float(np.linalg.norm(Tr)))
        T /= float(np.linalg.norm(T))
        if n in (1, 2, 10, 20, 40, 60, 80, 99, 100):
            ac, Y5c, Y10c, hc = extract_full(T)
            na = math.sqrt(120.0) * abs(ac)
            n5 = math.sqrt(72.0 * float(np.real(np.trace(Y5c @ Y5c))))
            n10 = math.sqrt(216.0 * float(np.real(np.trace(Y10c @ Y10c))))
            nh = math.sqrt(2160.0) * abs(hc)
            r5_2, r5_3, _, v5 = er(Y5c)
            r10_2, r10_3, _, v10 = er(Y10c)
            ang = math.degrees(math.asin(min(1.0, float(np.abs(v10.T.conj() @ v5)[0, 1]))))
            log(
                f"    {n:4d} | {na:6.4f} {n5:6.4f} {n10:6.4f} {nh:6.4f} | "
                f"({r5_2:.3e},{r5_3:.3e}) | ({r10_2:.3e},{r10_3:.3e}) | {ang:10.4f}"
            )
            csv_rows.append({
                "test": "114D_3gen_CKM_k06408", "n": n, "kappa": kap,
                "norm_a": na, "norm_5": n5, "norm_10": n10, "norm_h": nh,
                "y21_5": r5_2, "y31_5": r5_3, "y21_10": r10_2, "y31_10": r10_3, "ckm12_deg": ang,
            })

    # =========================================================================
    # [3] Full 114D with SU(5) -> SM breaking (X,Y = 0) at kappa = 0.6408 from COEXIST_4(P=2)
    # =========================================================================
    log("\n[3] Full 114D with SU(5) -> SM breaking (X,Y = 0) at kappa = 0.6408 from COEXIST_4(P=2) (n = 60):")
    # Start directly on the COEXIST_4(P=2) state and zero out X,Y (12..23)
    T_sm = make_T_114(a0, y5_0 * np.eye(3, dtype=complex), y10_0 * np.eye(3, dtype=complex)) + h0 * T_yuk
    T_sm[12:24, :, :] = 0.0; T_sm[:, 12:24, :] = 0.0; T_sm[:, :, 12:24] = 0.0
    T_sm /= float(np.linalg.norm(T_sm))

    def sm_norms(T):
        a3 = float(np.sum(T[:8, :8, :8] * f_sm[:8, :8, :8]) / np.sum(f_sm[:8, :8, :8] ** 2))
        a2 = float(np.sum(T[8:11, 8:11, 8:11] * f_sm[8:11, 8:11, 8:11]) / np.sum(f_sm[8:11, 8:11, 8:11] ** 2))
        def sec_n(off, dr, Rl, Ps):
            nrm_b = sum(np.sum((Ps @ Rl[g] @ Ps) ** 2) for g in range(12))
            s = 0.0
            for c in range(3):
                oc = off + dr * c
                val = sum(-np.sum(T[g, oc:oc + dr, oc:oc + dr] * (Ps @ Rl[g] @ Ps)) for g in range(12)) / nrm_b
                s += val * val
            return math.sqrt(3.0 * nrm_b * s)  # exact Frobenius norm in 114D!
        return (
            math.sqrt(24.0) * abs(a3), math.sqrt(6.0) * abs(a2),
            sec_n(24, 10, R10_sm, P_dc), sec_n(24, 10, R10_sm, P_L),
            sec_n(54, 20, R20_sm, P_Q), sec_n(54, 20, R20_sm, P_uc), sec_n(54, 20, R20_sm, P_ec),
            math.sqrt(n_yuk) * abs(float(np.sum(T * T_yuk) / n_yuk)),
        )

    log(f"    {'n':>4} | {'||a3||':>6} {'||a2||':>6} | {'||dc||':>7} {'||L||':>7} {'||Q||':>7} {'||uc||':>7} {'||ec||':>7} | {'||h||':>7}")
    for n in range(1, 61):
        Tr = tri(T_sm)
        T_sm = (1.0 - kap) * T_sm + kap * (Tr / float(np.linalg.norm(Tr)))
        T_sm /= float(np.linalg.norm(T_sm))
        if n in (1, 2, 10, 20, 40, 59, 60):
            na3, na2, ndc, nL, nQ, nuc, nec, nh = sm_norms(T_sm)
            log(f"    {n:4d} | {na3:6.4f} {na2:6.4f} | {ndc:7.4f} {nL:7.4f} {nQ:7.4f} {nuc:7.4f} {nec:7.4f} | {nh:7.4f}")

    # =========================================================================
    # [4] 122D 7-var exact polynomial (with su(3)_F) at kappa in [0.55, 0.68]
    # =========================================================================
    log("\n[4] 122D 7-var exact polynomial (aG, aF, y5, y10, z5, z10, h) Period-2 coexistence test (n=30,000):")
    u7_0 = np.array([-0.35, -0.25, 0.40, 0.40, 0.30, 0.30, 0.55], dtype=float)
    u7_0 /= float(np.linalg.norm(u7_0))
    log(f"    {'kappa':>7} | {'||aG||':>6} {'||aF||':>6} {'||y5||':>6} {'||y10||':>7} {'||z5||':>6} {'||z10||':>7} {'||h||':>6} | {'verdict'}")
    for kap7 in [0.55, 0.60, 0.62, 0.6408, 0.65, 0.66, 0.67]:
        u = u7_0.copy()
        for _ in range(30000):
            tu = tri7_ortho(u)
            u = (1.0 - kap7) * u + kap7 * (tu / float(np.linalg.norm(tu)))
            u /= float(np.linalg.norm(u))
        au = np.abs(u)
        n_alive = int(np.sum(au > 1e-4))
        vstr = f"COEXIST_7" if n_alive == 7 else f"ALIVE_{n_alive}"
        log(f"    {kap7:7.4f} | {au[0]:6.4f} {au[1]:6.4f} {au[2]:6.4f} {au[3]:7.4f} {au[4]:6.4f} {au[5]:7.4f} {au[6]:6.4f} | {vstr}")

    with OUT_CSV.open("w", newline="", encoding="utf-8") as fp:
        w = csv.DictWriter(fp, fieldnames=list(csv_rows[0].keys()))
        w.writeheader()
        w.writerows(csv_rows)

    log(f"\nElapsed: {time.time() - t0:.2f} s")
    OUT_TXT.write_text("\n".join(lines) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
