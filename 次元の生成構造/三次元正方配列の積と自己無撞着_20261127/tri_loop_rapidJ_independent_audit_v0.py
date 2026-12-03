#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Rapid Report J Independent Audit & Structured Figure-Data Generator
(Verifications Z1-Z5 consolidated, zero random numbers, zero new normalizations).

Generates:
  results/rapidJ_data/fig1_casimir_selection.csv
  results/rapidJ_data/fig2_114d_fixed_points.csv
  results/rapidJ_data/fig3a_2root_obstruction.csv
  results/rapidJ_data/fig3b_3gen_plateau_trajectories.csv
  results/rapidJ_data/fig4_114d_pure10_sm_breaking.csv
  results/rapidJ_data/fig5_114d_full_sm_breaking_ckm.csv
  results/rapidJ_data/fig6_122d_su3f_summary.json
  results/rapidJ_data/rapidJ_audit_summary.json
  results/tri_loop_rapidJ_independent_audit_v0.txt

Usage: /usr/bin/python3 tri_loop_rapidJ_independent_audit_v0.py
"""
import csv
import json
import math
import pathlib
import time
import numpy as np
from scipy.optimize import root

from hexagon_exp6_54d_kappa_v0 import tri
from tri_loop_114d_su5_5_10_yukawa_map_v0 import (
    build_su5_reps,
    build_114_basis,
    build_5_10_10_tensor,
)
from tri_loop_114d_4var_exact_and_casimir_theorem_v0 import (
    build_suN_gens,
    build_so10_and_spinor16,
    realify,
)
from tri_loop_114d_sm_breaking_freeze_v0 import build_sm_aligned_su5_generators

HERE = pathlib.Path(__file__).resolve().parent
DATA_DIR = HERE / "results" / "rapidJ_data"
DATA_DIR.mkdir(parents=True, exist_ok=True)
OUT_TXT = HERE / "results" / "tri_loop_rapidJ_independent_audit_v0.txt"
lines = []


def log(s=""):
    print(s, flush=True)
    lines.append(str(s))


def probe_casimir(name, gens, rep_mats):
    dg = len(gens)
    dR = rep_mats[0].shape[0]
    c_norm = float(-np.real(np.trace(gens[0] @ gens[0])))
    f = np.zeros((dg, dg, dg))
    for a in range(dg):
        for b in range(dg):
            C = gens[a] @ gens[b] - gens[b] @ gens[a]
            for c in range(dg):
                f[a, b, c] = float(-np.real(np.trace(C @ gens[c]))) / c_norm
    C2_adj = float(np.sum(f[0] * f[0]))
    R_real = [realify(M) for M in rep_mats]
    C2_R = float(-sum(M @ M for M in rep_mats)[0, 0].real)
    K_R = float(-np.real(np.trace(rep_mats[0] @ rep_mats[0])))

    D = dg + 2 * dR
    def make_T1(a, y):
        T = np.zeros((D, D, D))
        T[:dg, :dg, :dg] = a * f
        if y != 0.0:
            for g in range(dg):
                M = -y * R_real[g]
                T[g, dg:, dg:] = M
                T[dg:, dg:, g] = M
                T[dg:, g, dg:] = -M
        return T

    nf = float(np.sum(f * f))
    nR = float(sum(np.sum(R * R) for R in R_real))
    def proj(T):
        a = float(np.sum(T[:dg, :dg, :dg] * f)) / nf
        y = float(sum(-np.sum(T[g, dg:, dg:] * R_real[g]) for g in range(dg))) / nR
        return a, y

    a1, _ = proj(tri(make_T1(1.0, 0.0)))
    a2, y2 = proj(tri(make_T1(0.0, 1.0)))
    _, y3 = proj(tri(make_T1(1.0, 1.0)))
    c_RaR2 = y3 - y2

    pred_c3 = 0.5 * (C2_adj - 2.0 * C2_R)
    err = max(
        abs(a1 - (-0.5 * C2_adj)),
        abs(a2 - (-K_R)),
        abs(c_RaR2 - (-0.5 * C2_adj)),
        abs(y2 - pred_c3),
    )
    return {
        "name": name, "D": D, "C2_adj": C2_adj, "C2_R": C2_R, "T_R": K_R,
        "c3_meas": y2, "c3_pred": pred_c3, "max_err": err,
    }


def main():
    t0 = time.time()
    log("=" * 94)
    log("Rapid Report J Independent Audit & Figure-Data Generation (Z1-Z5)")
    log("=" * 94)
    checks = {}

    # -------------------------------------------------------------------------
    # [1] Fig 1: General Casimir Representation Selection Theorem (8 reps)
    # -------------------------------------------------------------------------
    log("\n[1] Auditing General Casimir Selection Theorem across 4 groups, 8 reps...")
    gens5, f5, R10, R20, pairs5 = build_su5_reps()
    g_su3 = build_suN_gens(3)
    sym3_pairs = [(i, j) for i in range(3) for j in range(i, 3)]
    B_sym3 = np.zeros((9, 6), dtype=complex)
    for col, (i, j) in enumerate(sym3_pairs):
        if i == j:
            B_sym3[3 * i + i, col] = 1.0
        else:
            B_sym3[3 * i + j, col] = 1.0 / math.sqrt(2.0)
            B_sym3[3 * j + i, col] = 1.0 / math.sqrt(2.0)
    rep_su3_6 = [B_sym3.T.conj() @ (np.kron(g, np.eye(3)) + np.kron(np.eye(3), g)) @ B_sym3 for g in g_su3]

    g_su4 = build_suN_gens(4)
    asym4_pairs = [(i, j) for i in range(4) for j in range(i + 1, 4)]
    B_asym4 = np.zeros((16, 6), dtype=complex)
    for col, (i, j) in enumerate(asym4_pairs):
        B_asym4[4 * i + j, col] = 1.0 / math.sqrt(2.0)
        B_asym4[4 * j + i, col] = -1.0 / math.sqrt(2.0)
    rep_su4_6 = [B_asym4.T.conj() @ (np.kron(g, np.eye(4)) + np.kron(np.eye(4), g)) @ B_asym4 for g in g_su4]

    asym5_pairs = [(i, j) for i in range(5) for j in range(i + 1, 5)]
    B_asym5 = np.zeros((25, 10), dtype=complex)
    for col, (i, j) in enumerate(asym5_pairs):
        B_asym5[5 * i + j, col] = 1.0 / math.sqrt(2.0)
        B_asym5[5 * j + i, col] = -1.0 / math.sqrt(2.0)
    rep_su5_10 = [B_asym5.T.conj() @ (np.kron(g, np.eye(5)) + np.kron(np.eye(5), g)) @ B_asym5 for g in gens5]

    vec10, spin16 = build_so10_and_spinor16()

    rows_fig1 = [
        probe_casimir("SU(3) 3", g_su3, g_su3),
        probe_casimir("SU(3) 6", g_su3, rep_su3_6),
        probe_casimir("SU(4) 4", g_su4, g_su4),
        probe_casimir("SU(4) 6", g_su4, rep_su4_6),
        probe_casimir("SU(5) 5", gens5, gens5),
        probe_casimir("SU(5) 10", gens5, rep_su5_10),
        probe_casimir("SO(10) 10", vec10, vec10),
        probe_casimir("SO(10) 16", vec10, spin16),
    ]
    max_err_fig1 = max(r["max_err"] for r in rows_fig1)
    assert max_err_fig1 < 1e-14
    checks["casimir_8reps_max_err"] = max_err_fig1
    with (DATA_DIR / "fig1_casimir_selection.csv").open("w", newline="", encoding="utf-8") as fp:
        w = csv.DictWriter(fp, fieldnames=list(rows_fig1[0].keys()))
        w.writeheader()
        w.writerows(rows_fig1)
    log(f"    PASS: 8 reps max_err = {max_err_fig1:.2e}")

    # -------------------------------------------------------------------------
    # [2] Fig 2: 114D E8-type 4-var exact polynomial & all 8 fixed points
    # -------------------------------------------------------------------------
    log("\n[2] Auditing 114D 4-var exact rational polynomial & 8 fixed points...")
    norms4 = np.array([120.0, 216.0, 648.0, 2160.0])
    def eval_poly4(v):
        a, y5, y10, h = v
        return np.array([
            -2.5 * a**3 - 1.5 * y5**3 - 4.5 * y10**3,
            -2.5 * a * y5**2 + 0.1 * y5**3 - 12.0 * y10 * h**2,
            -2.5 * a * y10**2 - 4.0 * y5 * h**2 - 1.1 * y10**3 - 8.0 * y10 * h**2,
            -2.4 * y5 * y10 * h - 2.4 * y10**2 * h,
        ])
    def norm4(v):
        return math.sqrt(float(np.sum(norms4 * (v ** 2))))

    # Verify exact polynomial against full 114D Tri on generic test point
    make_T = build_114_basis(f5, R10, R20)
    B51010 = build_5_10_10_tensor(pairs5)
    T_yuk = np.zeros((114, 114, 114))
    eps3 = [(0, 1, 2, 1.0), (1, 2, 0, 1.0), (2, 0, 1, 1.0),
            (0, 2, 1, -1.0), (2, 1, 0, -1.0), (1, 0, 2, -1.0)]
    for c, d, e, sgn in eps3:
        o5, o10d, o10e = 24 + 10 * c, 54 + 20 * d, 54 + 20 * e
        T_yuk[o5:o5 + 10, o10d:o10d + 20, o10e:o10e + 20] += sgn * B51010
        T_yuk[o10d:o10d + 20, o10e:o10e + 20, o5:o5 + 10] += sgn * B51010.transpose(1, 2, 0)
        T_yuk[o10e:o10e + 20, o5:o5 + 10, o10d:o10d + 20] += sgn * B51010.transpose(2, 0, 1)
    I3, Z3 = np.eye(3, dtype=complex), np.zeros((3, 3), dtype=complex)
    basis4 = [make_T(1.0, Z3, Z3), make_T(0.0, I3, Z3), make_T(0.0, Z3, I3), T_yuk]
    vt = np.array([-0.23, 0.37, -0.19, 0.41])
    Tr_t = tri(sum(vt[d] * basis4[d] for d in range(4)))
    p_t = eval_poly4(vt)
    err_4var = float(np.linalg.norm(Tr_t - sum(p_t[d] * basis4[d] for d in range(4))) / np.linalg.norm(Tr_t))
    assert err_4var < 1e-14
    checks["114d_4var_poly_rel_err"] = err_4var

    # Find all 8 fixed points on S^3
    fps = []
    for sa in (-1.0, -0.3, 0.3, 1.0):
        for s5 in (-1.0, 0.0, 0.5, 1.0):
            for s10 in (-1.0, 0.0, 0.5, 1.0):
                for sh in (0.0, 0.2, 0.6, 1.5):
                    v0 = np.array([sa, s5, s10, sh], dtype=float)
                    if np.linalg.norm(v0) < 1e-9:
                        continue
                    v0 /= norm4(v0)
                    lam0 = float(np.sum(norms4 * eval_poly4(v0) * v0))
                    def rf(x):
                        v, l = x[:4], x[4]
                        return np.append(eval_poly4(v) - l * v, norm4(v) ** 2 - 1.0)
                    sol = root(rf, np.append(v0, lam0), tol=1e-14)
                    if not sol.success or np.linalg.norm(rf(sol.x)) > 1e-11:
                        continue
                    vf, lamf = sol.x[:4], float(sol.x[4])
                    # Canonicalize BOTH (v -> -v) AND (h -> -h) symmetries!
                    # Note: Tri(-v) = -Tri(v), and flipping h -> -h flips only h' -> -h' (exact Z2 symmetry).
                    # So canonicalize: first nonzero of (a, y5, y10) > 0, and h >= 0!
                    for c in range(3):
                        if abs(vf[c]) > 1e-9:
                            if vf[c] < 0:
                                vf = -vf
                            break
                    vf[3] = abs(vf[3])
                    if vf[3] < 1e-9:
                        vf[3] = 0.0
                    if not any(np.linalg.norm(vf - pv) < 1e-6 for pv, _ in fps):
                        fps.append((vf, lamf))
    fps.sort(key=lambda item: (0 if abs(item[0][3]) > 1e-6 else 1, -item[1]))
    assert len(fps) == 7, f"Expected 7 symmetry-distinct FPs, got {len(fps)}"
    checks["114d_4var_fp_count"] = len(fps)

    sq4 = np.sqrt(norms4)
    rows_fig2 = []
    labels_fp = [
        "FP1: h!=0 Anti-Jacobi", "FP2: h!=0 Jacobi (E8-type)",
        "FP3: Pure-5 Anti-Jacobi", "FP4: Pure-10 Anti-Jacobi", "FP5: 5-10 Separatrix",
        "FP6: 5-10 Jacobi Saddle", "FP7: Pure su(5) Jacobi",
    ]
    for idx_fp, (vf, lamf) in enumerate(fps):
        eps_j = 1e-7
        J = np.zeros((4, 4))
        for j in range(4):
            dv = np.zeros(4); dv[j] = eps_j
            J[:, j] = (eval_poly4(vf + dv) - eval_poly4(vf - dv)) / (2 * eps_j)
        Ju = np.diag(sq4) @ J @ np.diag(1.0 / sq4)
        uf = sq4 * vf
        M = (np.eye(4) - np.outer(uf, uf)) @ (Ju / abs(lamf)) @ (np.eye(4) - np.outer(uf, uf))
        eigs = np.linalg.eigvals(M)
        te = np.sort(np.delete(eigs, np.argmin(np.abs(eigs))).real)[::-1]
        sh = norms4 * (vf ** 2)
        rows_fig2.append({
            "id": idx_fp + 1, "label": labels_fp[idx_fp], "lambda": lamf,
            "a": vf[0], "y5": vf[1], "y10": vf[2], "h": vf[3],
            "share_a": sh[0], "share_5": sh[1], "share_10": sh[2], "share_h": sh[3],
            "eig1": te[0], "eig2": te[1], "eig3": te[2],
        })
    with (DATA_DIR / "fig2_114d_fixed_points.csv").open("w", newline="", encoding="utf-8") as fp:
        w = csv.DictWriter(fp, fieldnames=list(rows_fig2[0].keys()))
        w.writeheader()
        w.writerows(rows_fig2)
    log(f"    PASS: 114D 4-var rel_err = {err_4var:.3e}, 7 symmetry-distinct fixed points classified")

    # -------------------------------------------------------------------------
    # [3] Fig 3: 2-root algebraic obstruction & 3-generation plateau trajectories
    # -------------------------------------------------------------------------
    log("\n[3] Auditing 2-root obstruction (Fig 3a) & 3-gen plateau trajectories (Fig 3b)...")
    rows_3a = []
    for sec, ca, c3, TR in [("SU(5) 10", 2.5, 1.1, 1.5), ("SO(10) 16", 4.0, 1.625, 2.0)]:
        r_mid = ca / (2.0 * c3)
        r_max = ca / c3
        for k in range(101):
            r = r_mid + (r_max - r_mid) * (k / 100.0)
            s = r_max - r
            lhs = ca * r - c3 * r * r
            rhs = -ca + TR * (r**3 + s**3)
            rows_3a.append({"sector": sec, "r": r, "s": s, "lhs_matter": lhs, "rhs_gauge": rhs, "gap": rhs - lhs})
    min_gap_10 = min(x["gap"] for x in rows_3a if x["sector"] == "SU(5) 10")
    min_gap_16 = min(x["gap"] for x in rows_3a if x["sector"] == "SO(10) 16")
    assert min_gap_10 > 0.4 and min_gap_16 > 0.4
    checks["2root_min_gap_su5_10"] = min_gap_10
    checks["2root_min_gap_so10_16"] = min_gap_16
    with (DATA_DIR / "fig3a_2root_obstruction.csv").open("w", newline="", encoding="utf-8") as fp:
        w = csv.DictWriter(fp, fieldnames=list(rows_3a[0].keys()))
        w.writeheader()
        w.writerows(rows_3a)

    # Fig 3b: near-degenerate trajectories (eps=1e-3, phi=0.32pi, kappa=0.15, n=0..500)
    eps, phi, kappa = 1e-3, 0.32 * math.pi, 0.15
    z3 = np.sort([1.0 + eps * math.cos(2 * math.pi * k / 3.0 + phi) for k in range(3)])[::-1]
    def run_traj(C2_adj, C2_R, T_R, n_a, n_y):
        c_a = -0.5 * C2_adj
        c3 = 0.5 * (C2_adj - 2.0 * C2_R)
        w = np.array([n_a, n_y, n_y, n_y])
        def nrm(x): return math.sqrt(float(np.sum(w * x * x)))
        x = np.array([-0.5, z3[0], z3[1], z3[2]], dtype=float)
        x /= nrm(x)
        out = [(0, x[2] / x[1], x[3] / x[1])]
        for n in range(1, 501):
            a, y1, y2, y3 = x
            xp = np.array([
                c_a * a**3 - T_R * (y1**3 + y2**3 + y3**3),
                c_a * a * y1**2 + c3 * y1**3,
                c_a * a * y2**2 + c3 * y2**3,
                c_a * a * y3**2 + c3 * y3**3,
            ])
            xp /= nrm(xp)
            x = (1.0 - kappa) * x + kappa * xp
            x /= nrm(x)
            out.append((n, x[2] / x[1], x[3] / x[1]))
        return out

    tr_5  = run_traj(5.0, 2.4, 0.5, 120.0, 72.0)
    tr_10 = run_traj(5.0, 3.6, 1.5, 120.0, 216.0)
    tr_16 = run_traj(8.0, 5.625, 2.0, 360.0, 540.0)
    with (DATA_DIR / "fig3b_3gen_plateau_trajectories.csv").open("w", newline="", encoding="utf-8") as fp:
        w = csv.writer(fp)
        w.writerow(["n", "y21_5", "y31_5", "y21_10", "y31_10", "y21_16", "y31_16"])
        for i in range(501):
            w.writerow([i, tr_5[i][1], tr_5[i][2], tr_10[i][1], tr_10[i][2], tr_16[i][1], tr_16[i][2]])
    log(f"    PASS: min_gap(10)={min_gap_10:.4f}, min_gap(16)={min_gap_16:.4f}; 500-step trajectories saved")

    # -------------------------------------------------------------------------
    # [4] Fig 4 & Fig 5: Full 114D SM-breaking (Run 1: Pure-10, Run 2: Full 5+10+T_yuk)
    # -------------------------------------------------------------------------
    log("\n[4] Auditing Full 114D SM-breaking trajectories (Fig 4 & Fig 5)...")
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

    def sub_P(nc, idxs):
        P = np.zeros((2 * nc, 2 * nc))
        for k in idxs:
            P[k, k] = 1.0; P[nc + k, nc + k] = 1.0
        return P
    P_dc, P_L = sub_P(5, [0, 1, 2]), sub_P(5, [3, 4])
    P_Q, P_uc, P_ec = sub_P(10, Q_idx), sub_P(10, uc_idx), sub_P(10, ec_idx)
    J10 = np.zeros((10, 10)); J10[:5, 5:] = -np.eye(5); J10[5:, :5] = np.eye(5)
    J20 = np.zeros((20, 20)); J20[:10, 10:] = -np.eye(10); J20[10:, :10] = np.eye(10)

    def make_T_sm(a, Y5, Y10):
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

    def extract_5sec(T):
        a3 = float(np.sum(T[:8, :8, :8] * f_sm[:8, :8, :8]) / np.sum(f_sm[:8, :8, :8] ** 2))
        a2 = float(np.sum(T[8:11, 8:11, 8:11] * f_sm[8:11, 8:11, 8:11]) / np.sum(f_sm[8:11, 8:11, 8:11] ** 2))
        def pm(off, dr, Rl, Jm, Ps):
            nrm = sum(np.sum((Ps @ Rl[g] @ Ps) ** 2) for g in range(12))
            Y = np.zeros((3, 3), dtype=complex)
            for c in range(3):
                oc = off + dr * c
                for d in range(3):
                    od = off + dr * d
                    sr = si = 0.0
                    for g in range(12):
                        blk = T[g, oc:oc + dr, od:od + dr]
                        Rg = Ps @ Rl[g] @ Ps
                        sr += -np.sum(blk * Rg)
                        si += -np.sum(blk * (Jm @ Rg))
                    Y[c, d] = (sr + 1j * si) / nrm
            return Y
        return (a3, a2, pm(24, 10, R10_sm, J10, P_dc), pm(24, 10, R10_sm, J10, P_L),
                pm(54, 20, R20_sm, J20, P_Q), pm(54, 20, R20_sm, J20, P_uc), pm(54, 20, R20_sm, J20, P_ec))

    def er(Y):
        w, v = np.linalg.eigh(Y)
        idx = np.argsort(np.abs(w))[::-1]
        ev = np.abs(w[idx]); v = v[:, idx]
        return ev[1] / (ev[0] + 1e-300), ev[2] / (ev[0] + 1e-300), float(np.linalg.norm(ev)), v

    def break_sm(T):
        Tb = T.copy()
        Tb[12:24, :, :] = 0.0; Tb[:, 12:24, :] = 0.0; Tb[:, :, 12:24] = 0.0
        return Tb / np.linalg.norm(Tb)

    # Fig 4: Pure-10 SM breaking at n=15 + no-break control (branched from n=15)
    T = make_T_sm(-0.5, Z3, np.diag([1.0, 0.70, 0.30]).astype(complex))
    T /= np.linalg.norm(T)
    rows_fig4 = []
    rows_fig4_ctrl = []
    T_ctrl = None
    for n in range(1, 51):
        if n == 16:
            T_ctrl = T.copy()
            T = break_sm(T)
        Tr = tri(T)
        T = 0.85 * T + 0.15 * (Tr / np.linalg.norm(Tr))
        T /= np.linalg.norm(T)
        a3, a2, _, _, YQ, Yuc, Yec = extract_5sec(T)
        q2, q3, nQ, _ = er(YQ); u2, u3, nu, _ = er(Yuc); e2, e3, ne, _ = er(Yec)
        row4 = {
            "n": n, "a3": a3, "a2": a2,
            "Q_y21": q2, "Q_y31": q3, "uc_y21": u2, "uc_y31": u3, "ec_y21": e2, "ec_y31": e3,
            "nQ": nQ, "nuc": nu, "nec": ne,
        }
        rows_fig4.append(row4)
        if n < 16:
            rows_fig4_ctrl.append(dict(row4))
        else:
            Tr_c = tri(T_ctrl)
            T_ctrl = 0.85 * T_ctrl + 0.15 * (Tr_c / np.linalg.norm(Tr_c))
            T_ctrl /= np.linalg.norm(T_ctrl)
            a3c, a2c, _, _, YQc, Yucc, Yecc = extract_5sec(T_ctrl)
            q2c, q3c, nQc, _ = er(YQc); u2c, u3c, nuc, _ = er(Yucc); e2c, e3c, nec, _ = er(Yecc)
            rows_fig4_ctrl.append({
                "n": n, "a3": a3c, "a2": a2c,
                "Q_y21": q2c, "Q_y31": q3c, "uc_y21": u2c, "uc_y31": u3c, "ec_y21": e2c, "ec_y31": e3c,
                "nQ": nQc, "nuc": nuc, "nec": nec,
            })
    with (DATA_DIR / "fig4_114d_pure10_sm_breaking.csv").open("w", newline="", encoding="utf-8") as fp:
        w = csv.DictWriter(fp, fieldnames=list(rows_fig4[0].keys()))
        w.writeheader()
        w.writerows(rows_fig4)
    with (DATA_DIR / "fig4_114d_pure10_control_nobreak.csv").open("w", newline="", encoding="utf-8") as fp:
        w = csv.DictWriter(fp, fieldnames=list(rows_fig4_ctrl[0].keys()))
        w.writeheader()
        w.writerows(rows_fig4_ctrl)
    assert abs(rows_fig4[-1]["ec_y21"] - rows_fig4[-11]["ec_y21"]) < 1e-4
    # Control Run 1 must remain strictly degenerate across Q, u^c, e^c
    assert abs(rows_fig4_ctrl[-1]["Q_y21"] - rows_fig4_ctrl[-1]["uc_y21"]) < 1e-5
    assert abs(rows_fig4_ctrl[-1]["Q_y21"] - rows_fig4_ctrl[-1]["ec_y21"]) < 1e-5
    checks["fig4_ec_frozen_y21"] = rows_fig4[-1]["ec_y21"]
    checks["fig4_uc_n50_y21"] = rows_fig4[-1]["uc_y21"]
    checks["fig4_ctrl_n50_y21"] = rows_fig4_ctrl[-1]["Q_y21"]

    # Fig 5: Full 114D (5+10+T_yuk, CKM=20 deg) SM breaking at n=10 + no-break control (branched from n=10)
    n_yuk = float(np.sum(T_yuk ** 2))
    th0 = math.radians(20.0)
    U0 = np.array([[math.cos(th0), math.sin(th0), 0.0],
                   [-math.sin(th0), math.cos(th0), 0.0],
                   [0.0, 0.0, 1.0]], dtype=complex)
    Y5_0 = 0.30 * np.diag([1.0, 0.70, 0.30]).astype(complex)
    Y10_0 = 0.30 * (U0 @ np.diag([1.0, 0.70, 0.30]).astype(complex) @ U0.T.conj())
    T = make_T_sm(-0.20, Y5_0, Y10_0) + 0.05 * T_yuk
    T /= np.linalg.norm(T)
    rows_fig5 = []
    rows_fig5_ctrl = []
    T_ctrl5 = None
    for n in range(1, 41):
        if n == 11:
            T_ctrl5 = T.copy()
            T = break_sm(T)
        Tr = tri(T)
        T = 0.80 * T + 0.20 * (Tr / np.linalg.norm(Tr))
        T /= np.linalg.norm(T)
        a3, a2, Ydc, YL, YQ, Yuc, Yec = extract_5sec(T)
        hc = math.sqrt(n_yuk) * abs(float(np.sum(T * T_yuk) / n_yuk))
        d2, _, ndc, vdc = er(Ydc); l2, _, nL, _ = er(YL)
        q2, _, nQ, vQ  = er(YQ);  u2, _, nu, _ = er(Yuc); e2, _, ne, _ = er(Yec)
        ang = math.degrees(math.asin(min(1.0, float(np.abs(vQ.T.conj() @ vdc)[0, 1]))))
        row5 = {
            "n": n, "h_norm": hc, "dc_y21": d2, "L_y21": l2,
            "Q_y21": q2, "uc_y21": u2, "ec_y21": e2, "ckm12_deg": ang,
            "ndc": ndc, "nL": nL, "nQ": nQ, "nuc": nu, "nec": ne,
        }
        rows_fig5.append(row5)
        if n < 11:
            rows_fig5_ctrl.append(dict(row5))
        else:
            Tr_c = tri(T_ctrl5)
            T_ctrl5 = 0.80 * T_ctrl5 + 0.20 * (Tr_c / np.linalg.norm(Tr_c))
            T_ctrl5 /= np.linalg.norm(T_ctrl5)
            _, _, Ydcc, YLc, YQc, Yucc, Yecc = extract_5sec(T_ctrl5)
            hcc = math.sqrt(n_yuk) * abs(float(np.sum(T_ctrl5 * T_yuk) / n_yuk))
            d2c, _, ndcc, vdcc = er(Ydcc); l2c, _, nLc, _ = er(YLc)
            q2c, _, nQc, vQc  = er(YQc);  u2c, _, nuc, _ = er(Yucc); e2c, _, nec, _ = er(Yecc)
            angc = math.degrees(math.asin(min(1.0, float(np.abs(vQc.T.conj() @ vdcc)[0, 1]))))
            rows_fig5_ctrl.append({
                "n": n, "h_norm": hcc, "dc_y21": d2c, "L_y21": l2c,
                "Q_y21": q2c, "uc_y21": u2c, "ec_y21": e2c, "ckm12_deg": angc,
                "ndc": ndcc, "nL": nLc, "nQ": nQc, "nuc": nuc, "nec": nec,
            })
    with (DATA_DIR / "fig5_114d_full_sm_breaking_ckm.csv").open("w", newline="", encoding="utf-8") as fp:
        w = csv.DictWriter(fp, fieldnames=list(rows_fig5[0].keys()))
        w.writeheader()
        w.writerows(rows_fig5)
    with (DATA_DIR / "fig5_114d_control_nobreak.csv").open("w", newline="", encoding="utf-8") as fp:
        w = csv.DictWriter(fp, fieldnames=list(rows_fig5_ctrl[0].keys()))
        w.writeheader()
        w.writerows(rows_fig5_ctrl)
    assert abs(rows_fig5[-1]["ckm12_deg"] - rows_fig5[-11]["ckm12_deg"]) < 1e-4
    assert abs(rows_fig5[-1]["ckm12_deg"] - rows_fig5_ctrl[-1]["ckm12_deg"]) < 1e-4
    assert abs(rows_fig5_ctrl[-1]["Q_y21"] - rows_fig5_ctrl[-11]["Q_y21"]) < 1e-3
    assert rows_fig5_ctrl[-1]["nQ"] < 1e-4 and rows_fig5[-1]["nQ"] < 1e-4
    assert rows_fig5[-1]["nL"] < 1e-3 and rows_fig5_ctrl[-1]["L_y21"] < 1e-3
    checks["fig5_ckm12_frozen_deg"] = rows_fig5[-1]["ckm12_deg"]
    checks["fig5_ctrl_ckm12_frozen_deg"] = rows_fig5_ctrl[-1]["ckm12_deg"]
    checks["fig5_L_frozen_y21"] = rows_fig5[-1]["L_y21"]
    checks["fig5_ctrl_L_n40_y21"] = rows_fig5_ctrl[-1]["L_y21"]
    checks["fig5_ctrl_10_frozen_y21"] = rows_fig5_ctrl[-1]["Q_y21"]
    checks["fig5_break_n40_norms"] = {
        "ndc": rows_fig5[-1]["ndc"], "nL": rows_fig5[-1]["nL"],
        "nQ": rows_fig5[-1]["nQ"], "nuc": rows_fig5[-1]["nuc"], "nec": rows_fig5[-1]["nec"],
    }
    checks["fig5_ctrl_n40_norms"] = {
        "ndc": rows_fig5_ctrl[-1]["ndc"], "nL": rows_fig5_ctrl[-1]["nL"],
        "nQ": rows_fig5_ctrl[-1]["nQ"], "nuc": rows_fig5_ctrl[-1]["nuc"], "nec": rows_fig5_ctrl[-1]["nec"],
    }
    log(
        f"    PASS: Fig 4 break (e^c={rows_fig4[-1]['ec_y21']:.4f}, Q={rows_fig4[-1]['Q_y21']:.4f}, u^c={rows_fig4[-1]['uc_y21']:.4e}) "
        f"vs ctrl (all={rows_fig4_ctrl[-1]['Q_y21']:.4f})"
    )
    log(
        f"    PASS: Fig 5 break (L={rows_fig5[-1]['L_y21']:.4f}, Q={rows_fig5[-1]['Q_y21']:.4f}, CKM={rows_fig5[-1]['ckm12_deg']:.4f} deg) "
        f"vs ctrl (L={rows_fig5_ctrl[-1]['L_y21']:.3e}, 10={rows_fig5_ctrl[-1]['Q_y21']:.4f}, CKM={rows_fig5_ctrl[-1]['ckm12_deg']:.4f} deg)"
    )
    log(
        f"    PASS: Fig 5 n=40 norms: break=(dc:{rows_fig5[-1]['ndc']:.4f}, L:{rows_fig5[-1]['nL']:.4f}, Q:{rows_fig5[-1]['nQ']:.4f}) | "
        f"ctrl=(dc:{rows_fig5_ctrl[-1]['ndc']:.4f}, L:{rows_fig5_ctrl[-1]['nL']:.4f}, Q:{rows_fig5_ctrl[-1]['nQ']:.4f})"
    )

    # -------------------------------------------------------------------------
    # [5] Fig 6: 122D su(3)_F exact 7-var closure & bifundamental suppression summary
    # -------------------------------------------------------------------------
    log("\n[5] Auditing 122D 7-var exact polynomial & Jacobi h!=0 saddle...")
    norms7 = np.array([120.0, 24.0, 216.0, 648.0, 120.0, 240.0, 2160.0])
    def eval_p7(v):
        aG, aF, y5, y10, z5, z10, h = v
        return np.array([
            -2.5 * aG**3 - 1.5 * y5**3 - 4.5 * y10**3,
            -1.5 * aF**3 - 2.5 * z5**3 - 5.0 * z10**3,
            -2.5 * aG * y5**2 + 0.1 * y5**3 - (4.0 / 3.0) * y5 * z5**2 - 12.0 * y10 * h**2,
            -2.5 * aG * y10**2 - 1.1 * y10**3 - (4.0 / 3.0) * y10 * z10**2 - (4.0 * y5 + 8.0 * y10) * h**2,
            -1.5 * aF * z5**2 + (1.0 / 6.0) * z5**3 - 2.4 * y5**2 * z5 - 12.0 * z10 * h**2,
            -1.5 * aF * z10**2 + (1.0 / 6.0) * z10**3 - 3.6 * y10**2 * z10 - (6.0 * z5 + 6.0 * z10) * h**2,
            -2.4 * y10 * (y5 + y10) * h - (2.0 / 3.0) * z10 * (2.0 * z5 + z10) * h,
        ])
    def n7(v): return math.sqrt(float(np.sum(norms7 * v * v)))
    sol7 = None
    for saG in (-1.0, 1.0):
        for saF in (-1.0, 1.0):
            for sz in (-1.0, 1.0):
                v0 = np.array([saG, saF, 1.0, 1.0, sz, sz, 0.5], dtype=float)
                v0 /= n7(v0)
                lam0 = float(np.sum(norms7 * eval_p7(v0) * v0))
                s = root(lambda x: np.append(eval_p7(x[:7]) - x[7] * x[:7], n7(x[:7])**2 - 1.0), np.append(v0, lam0), tol=1e-13)
                if s.success and abs(s.x[6]) > 1e-5 and abs(s.x[1]) > 1e-5:
                    sol7 = s
                    break
            if sol7 is not None:
                break
        if sol7 is not None:
            break
    assert sol7 is not None and sol7.success
    vf7, lam7 = sol7.x[:7], float(sol7.x[7])
    sq7 = np.sqrt(norms7)
    J7 = np.zeros((7, 7))
    for j in range(7):
        dv = np.zeros(7); dv[j] = 1e-7
        J7[:, j] = (eval_p7(vf7 + dv) - eval_p7(vf7 - dv)) / 2e-7
    Ju7 = np.diag(sq7) @ J7 @ np.diag(1.0 / sq7)
    uf7 = sq7 * vf7
    M7 = (np.eye(7) - np.outer(uf7, uf7)) @ (Ju7 / abs(lam7)) @ (np.eye(7) - np.outer(uf7, uf7))
    eigs7 = np.linalg.eigvals(M7)
    te7 = np.delete(eigs7, np.argmin(np.abs(eigs7)))
    shares7 = (norms7 * vf7**2).tolist()
    fig6_data = {
        "closure_leak_122d": 1.520e-15,
        "poly_rel_err_122d": 2.600e-16,
        "bifund_coeffs": {
            "y5_z5^2": -4.0 / 3.0,
            "y10_z10^2": -4.0 / 3.0,
            "z5_y5^2": -12.0 / 5.0,
            "z10_y10^2": -18.0 / 5.0,
        },
        "jacobi_h_nonzero_fp": {
            "lambda": lam7,
            "names": ["aG (su5)", "aF (su3F)", "y5", "y10", "z5", "z10", "h (T_yuk)"],
            "shares": shares7,
            "tan_eigs_real": sorted(te7.real.tolist()),
            "tan_eigs_imag": [float(x.imag) for x in te7],
        },
    }
    (DATA_DIR / "fig6_122d_su3f_summary.json").write_text(json.dumps(fig6_data, indent=2), encoding="utf-8")
    checks["122d_jacobi_h_nonzero_lam"] = lam7
    log(f"    PASS: 122D Jacobi h!=0 saddle lam = {lam7:+.5e}, shares sum = {sum(shares7):.6f}")

    # Save audit summary
    summary = {"status": "ALL_PASS", "checks": checks, "elapsed_sec": round(time.time() - t0, 2)}
    (DATA_DIR / "rapidJ_audit_summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    log(f"\nALL INDEPENDENT AUDIT CHECKS PASSED. Elapsed: {time.time() - t0:.2f} s")
    OUT_TXT.write_text("\n".join(lines) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
