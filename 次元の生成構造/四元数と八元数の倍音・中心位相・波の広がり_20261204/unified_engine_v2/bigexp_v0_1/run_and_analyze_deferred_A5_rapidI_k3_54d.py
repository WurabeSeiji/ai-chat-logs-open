#!/usr/bin/env python3
"""
Deferred Additional Experiment A5: Rapid Report I
  Part 1: K=3 internal 7D exact closure survival band [0.6350, 0.6550] (2,000 steps, 256 & 512-bit mpmath)
  Part 2: Full 54D simultaneous SU(5)->G_SM + 3-gen breaking (Verification O) on bigexp_v0_1
          (2,000 steps, --antisym --sign-align, 256 & 512-bit)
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
import hexagon_exp6_54d_kappa_v0 as m54
import hexagon_exp10_54d_symmetry_restricted_v0 as e10
from tri_loop_42d_sm_matrix_map_v0 import build_sm_generators, real10
from run_and_analyze_deferred_A4_rapidH_odd_shells import (
    build_M_mp,
    build_sym_basis,
    build_sym_operator_MT_pow_K,
)

ENGINE = os.path.join(SCRIPT_DIR, "tri_bigexp_mp_engine")
OUT_BASE = os.path.join(SCRIPT_DIR, "runs", "deferred_A5_rapidI_k3_54d")


def run_engine(args: list[str]) -> tuple[int, str, str]:
    p = subprocess.run([ENGINE] + args, capture_output=True, text=True)
    return p.returncode, p.stdout.strip(), p.stderr.strip()


def load_normalized_np(path: str, eval_prec: int = 320) -> np.ndarray:
    st = tbio.load_bigexp_state_mpmath(path, eval_prec)
    N = st["N"]
    ea = st["entries"]
    arr = np.zeros((N, N, N), dtype=np.float64)
    if not ea:
        return arr
    with mpmath.workprec(eval_prec):
        emax = max(e for _, e in ea.values())
        guard = eval_prec // 2 + 64
        vals = {}
        n2 = mpmath.mpf(0)
        for idx, (m, e) in ea.items():
            if e - emax >= -guard:
                v = mpmath.ldexp(m, e - emax)
                vals[idx] = v
                n2 += v * v
        invn = mpmath.mpf(1) / mpmath.sqrt(n2)
        for (i, j, k), v in vals.items():
            arr[i, j, k] = float(v * invn)
    return arr


def proj_dist_states(pa: str, pb: str, eval_prec: int = 320) -> str:
    sa = tbio.load_bigexp_state_mpmath(pa, eval_prec)
    sb = tbio.load_bigexp_state_mpmath(pb, eval_prec)
    ea, eb = sa["entries"], sb["entries"]
    if not ea or not eb:
        return "1.0"
    with mpmath.workprec(eval_prec):
        ema = max(e for _, e in ea.values())
        emb = max(e for _, e in eb.values())
        guard = eval_prec // 2 + 64
        ua = {k: mpmath.ldexp(m, e - ema) for k, (m, e) in ea.items() if e - ema >= -guard}
        ub = {k: mpmath.ldexp(m, e - emb) for k, (m, e) in eb.items() if e - emb >= -guard}
        na2 = sum(v * v for v in ua.values())
        nb2 = sum(v * v for v in ub.values())
        dot = sum(ua[k] * ub[k] for k in set(ua.keys()) & set(ub.keys()))
        cos2 = (dot * dot) / (na2 * nb2)
        if cos2 >= 1:
            return "0.0"
        return mpmath.nstr(mpmath.sqrt(1 - cos2), 10)


def build_D_ex_7d_float():
    """Build exact 7D internal closure structure tensor D_ex[al, be, ga, de] from 54D."""
    Bf = e10.base_f()
    Bcc = [e10.base_cd(c, c, False) for c in range(3)]
    basis = [Bf / np.linalg.norm(Bf)] + [B / np.linalg.norm(B) for B in Bcc]
    for _ in range(3):
        d_cur = len(basis)
        added = 0
        for al in range(d_cur):
            for be in range(d_cur):
                for ga in range(al, d_cur):
                    S1 = m54.sandwich(basis[al], basis[be], basis[ga])
                    S = S1 if al == ga else 0.5 * (S1 + m54.sandwich(basis[ga], basis[be], basis[al]))
                    R = S.copy()
                    for b in basis:
                        R = R - float(np.vdot(R, b)) * b
                    nR, nS = float(np.linalg.norm(R)), float(np.linalg.norm(S))
                    if nS > 1e-13 and nR / nS > 1e-10:
                        for b in basis:
                            R = R - float(np.vdot(R, b)) * b
                        basis.append(R / float(np.linalg.norm(R)))
                        added += 1
        if added == 0:
            break
    assert len(basis) == 7
    D_ex = np.zeros((7, 7, 7, 7), dtype=np.float64)
    for al in range(7):
        for be in range(7):
            for ga in range(al, 7):
                S1 = m54.sandwich(basis[al], basis[be], basis[ga])
                S = S1 if al == ga else 0.5 * (S1 + m54.sandwich(basis[ga], basis[be], basis[al]))
                coeffs = np.array([float(np.vdot(S, basis[de])) for de in range(7)])
                D_ex[al, be, ga, :] = coeffs
                D_ex[ga, be, al, :] = coeffs
    return D_ex


def run_part1_K3_7d():
    """
    Part 1: K=3 internal 7D exact closure survival band [0.6350, 0.6550] for 2,000 steps.
    Note: D_ex is extracted in float64 (closure leak 6.3e-16) and promoted to 256/512-bit mpmath
    to eliminate all runtime rounding/underflow during the 2,000-step iteration.
    Uses exact S_3 external symmetry (20 external modes x 7 internal modes = 140 variables).
    """
    D_ex_np = build_D_ex_7d_float()
    # Extract nonzero entries of D_ex
    nz_D = []
    for al in range(7):
        for be in range(7):
            for ga in range(7):
                for de in range(7):
                    v = D_ex_np[al, be, ga, de]
                    if abs(v) > 1e-13:
                        nz_D.append((al, be, ga, de, v))
    print(f"[A5-P1] 7D D_ex nonzero entries = {len(nz_D)}", flush=True)

    kappas = ["0.625", "0.630", "0.634", "0.635", "0.640", "0.645", "0.650", "0.655", "0.656", "0.660", "0.665"]
    n_steps = 2000
    p1_results = []

    for ks in kappas:
        rec = {"kappa": ks, "steps": n_steps, "runs": {}}
        for prec in (256, 512):
            with mpmath.workprec(prec):
                M = build_M_mp()
                tuples, mult, idx_map = build_sym_basis(3)
                A = build_sym_operator_MT_pow_K(3, tuples, M)
                E_dim = len(tuples)  # 20
                iR = idx_map[(0, 0, 3, 0)]
                iQ = idx_map[(0, 0, 0, 3)]

                # Build D_ex in mpmath
                D_nz = [(al, be, ga, de, mpmath.mpf(repr(float(v)))) for al, be, ga, de, v in nz_D]
                # Pre-group D_nz by (al, ga) -> list of (be, de, val)
                D_by_ag = {}
                for al, be, ga, de, val in D_nz:
                    D_by_ag.setdefault((al, ga), []).append((be, de, val))

                # Initial internal state
                u_int = [mpmath.mpf(0)] * 7
                u_int[0] = (-mpmath.sqrt(5) / 60) * mpmath.sqrt(120)
                for c in range(3):
                    u_int[1 + c] = (mpmath.sqrt(5) / 12) * mpmath.sqrt(8)
                ni = mpmath.sqrt(sum(v * v for v in u_int))
                u_int = [v / ni for v in u_int]
                phi = mpmath.pi / 4
                d_gen = sorted([mpmath.cos(2 * mpmath.pi * k / 3 + phi) for k in range(3)], reverse=True)
                for c in range(3):
                    u_int[1 + c] *= (1 + mpmath.mpf("1e-3") * d_gen[c])
                ni = mpmath.sqrt(sum(v * v for v in u_int))
                u_int = [v / ni for v in u_int]

                # Initial external S_3 vector
                u4 = [mpmath.mpf(1) / mpmath.sqrt(8), mpmath.sqrt(3) / mpmath.sqrt(8),
                      mpmath.mpf(1) / mpmath.sqrt(8), mpmath.sqrt(3) / mpmath.sqrt(8)]
                u3 = []
                for c in tuples:
                    v = (u4[0] ** c[0]) * (u4[1] ** c[1]) * (u4[2] ** c[2]) * (u4[3] ** c[3])
                    if c == (0, 0, 3, 0) or c == (0, 0, 0, 3):
                        v += mpmath.mpf("1e-3")
                    u3.append(v)
                nu3 = mpmath.sqrt(sum(mult[i] * u3[i] * u3[i] for i in range(E_dim)))
                u3 = [v / nu3 for v in u3]

                # X[e][a]
                X = [[u3[e] * u_int[a] for a in range(7)] for e in range(E_dim)]
                kap = mpmath.mpf(ks)
                omk = mpmath.mpf(1) - kap

                def measure(X_cur):
                    # Matter energy: a in {1,2,3}
                    em = sum(mult[e] * sum(X_cur[e][a] ** 2 for a in (1, 2, 3)) for e in range(E_dim))
                    # Q/R ratio on matter modes (norm of X[iQ][1..3] / X[iR][1..3])
                    nQ = mpmath.sqrt(sum(X_cur[iQ][a] ** 2 for a in (1, 2, 3)))
                    nR = mpmath.sqrt(sum(X_cur[iR][a] ** 2 for a in (1, 2, 3)))
                    qr = (nQ / nR) if nR > 0 else mpmath.inf
                    return mpmath.sqrt(em), qr

                y_snap = {}
                for step in range(1, n_steps + 1):
                    # Compute Tri_K3(X)
                    out = [[mpmath.mpf(0)] * 7 for _ in range(E_dim)]
                    for (al, ga), lst in D_by_ag.items():
                        # y_e = X[e][al] * X[e][ga]
                        ye = [X[e][al] * X[e][ga] for e in range(E_dim)]
                        # p_e = (A @ ye)_e
                        pe = [sum(A[e][j] * ye[j] for j in range(E_dim)) for e in range(E_dim)]
                        for be, de, val in lst:
                            for e in range(E_dim):
                                out[e][de] += val * X[e][be] * pe[e]
                    # Normalize out
                    n_out = mpmath.sqrt(sum(mult[e] * sum(out[e][a] ** 2 for a in range(7)) for e in range(E_dim)))
                    # Sign align with X
                    dot = sum(mult[e] * sum(out[e][a] * X[e][a] for a in range(7)) for e in range(E_dim))
                    sgn = mpmath.mpf(1) if dot >= 0 else mpmath.mpf(-1)
                    sc = sgn * kap / n_out
                    Xn = [[omk * X[e][a] + sc * out[e][a] for a in range(7)] for e in range(E_dim)]
                    n_xn = mpmath.sqrt(sum(mult[e] * sum(Xn[e][a] ** 2 for a in range(7)) for e in range(E_dim)))
                    inv = mpmath.mpf(1) / n_xn
                    X = [[v * inv for v in row] for row in Xn]
                    if step in (300, 600, 1000, 2000):
                        ym, qr = measure(X)
                        y_snap[step] = (mpmath.nstr(ym, 10), mpmath.nstr(qr, 10))

                rec["runs"][str(prec)] = {
                    "y_300": y_snap[300][0],
                    "y_600": y_snap[600][0],
                    "y_1000": y_snap[1000][0],
                    "y_2000": y_snap[2000][0],
                    "qr_600": y_snap[600][1],
                    "qr_2000": y_snap[2000][1],
                    "alive_2000": float(y_snap[2000][0]) > 1e-3,
                }
        p1_results.append(rec)
        r2, r5 = rec["runs"]["256"], rec["runs"]["512"]
        print(
            f"[A5-P1] k={ks:5s} | 256: y600={r2['y_600']:>11s} y2000={r2['y_2000']:>11s} qr2000={r2['qr_2000']:>10s} | "
            f"512: y2000={r5['y_2000']:>11s} qr2000={r5['qr_2000']:>10s}",
            flush=True,
        )
    return p1_results


def run_part2_54d_verifO():
    """
    Part 2: Full 54D simultaneous SU(5)->G_SM + 3-gen breaking (Verification O)
    on unified bigexp_v0_1 engine (--antisym --sign-align, kappa=0.64, 2,000 steps, 256 & 512-bit).
    """
    gens = build_sm_generators()
    f24 = np.zeros((24, 24, 24))
    for a in range(24):
        for b in range(24):
            C = gens[a] @ gens[b] - gens[b] @ gens[a]
            for c in range(24):
                f24[a, b, c] = -2.0 * np.real(np.trace(C @ gens[c]))
    R10 = [real10(g) for g in gens]

    idx_su3 = set(range(0, 8))
    idx_su2 = set(range(8, 11))
    idx_u1 = {11}
    idx_xy = set(range(12, 24))
    idx_d = [0, 1, 2, 5, 6, 7]
    idx_L = [3, 4, 8, 9]

    Bf3 = np.zeros((54, 54, 54))
    Bf2 = np.zeros((54, 54, 54))
    Bf3X = np.zeros((54, 54, 54))
    Bf2X = np.zeros((54, 54, 54))
    Bf1X = np.zeros((54, 54, 54))
    for a in range(24):
        for b in range(24):
            for c in range(24):
                val = f24[a, b, c]
                if abs(val) < 1e-14:
                    continue
                s = {a, b, c}
                if s <= idx_su3:
                    Bf3[a, b, c] = val
                elif s <= idx_su2:
                    Bf2[a, b, c] = val
                elif len(s & idx_xy) == 2:
                    if s & idx_su3:
                        Bf3X[a, b, c] = val
                    elif s & idx_su2:
                        Bf2X[a, b, c] = val
                    elif s & idx_u1:
                        Bf1X[a, b, c] = val

    def make_mat54_gen(gauge_set, mask_rows, mask_cols, cp):
        T = np.zeros((54, 54, 54))
        mask = np.zeros((10, 10))
        for i in mask_rows:
            for j in mask_cols:
                mask[i, j] = 1.0
        o = 24 + 10 * cp
        for a in gauge_set:
            M = -(R10[a] * mask)
            T[a, o:o+10, o:o+10] += M
            T[o:o+10, o:o+10, a] += M
            T[o:o+10, a, o:o+10] -= M
        return T

    B3d = [make_mat54_gen(idx_su3, idx_d, idx_d, c) for c in range(3)]
    B1d = [make_mat54_gen(idx_u1, idx_d, idx_d, c) for c in range(3)]
    B2L = [make_mat54_gen(idx_su2, idx_L, idx_L, c) for c in range(3)]
    B1L = [make_mat54_gen(idx_u1, idx_L, idx_L, c) for c in range(3)]
    BXm = [make_mat54_gen(idx_xy, idx_d, idx_L, c) + make_mat54_gen(idx_xy, idx_L, idx_d, c) for c in range(3)]

    n_f3 = float(np.vdot(Bf3, Bf3))
    n_f2 = float(np.vdot(Bf2, Bf2))
    n_3d = float(np.vdot(B3d[0], B3d[0]))
    n_2L = float(np.vdot(B2L[0], B2L[0]))
    n_1L = float(np.vdot(B1L[0], B1L[0]))

    phi = 0.25 * math.pi
    d_gen = sorted([math.cos(2.0 * math.pi * k / 3.0 + phi) for k in range(3)], reverse=True)
    eps_sm = 1e-3
    eps_gen = 1e-3
    T0 = -0.6 * (Bf3 + Bf2 + (1.0 - eps_sm) * (Bf3X + Bf2X + Bf1X))
    for c in range(3):
        w = 1.0 + eps_gen * d_gen[c]
        T0 = T0 + w * (B3d[c] + B1d[c] + B2L[c] + B1L[c] + (1.0 - eps_sm) * BXm[c])
    T0 = T0 / np.linalg.norm(T0)

    entries = {}
    nz = np.argwhere(np.abs(T0) > 1e-15)
    for i, j, k in nz:
        entries[(int(i), int(j), int(k))] = repr(float(T0[i, j, k]))
    init_p = os.path.join(OUT_BASE, "init_54d_verifO.tri2")
    tbio.write_bigexp_state_dec(init_p, 54, entries, E=0, tau=0, prec_bits=512)
    print(f"[A5-P2] Wrote 54D Verif O init (nz={len(entries)})", flush=True)

    def measure_54d(T):
        c3 = abs(float(np.vdot(T, Bf3)) / n_f3)
        c2 = abs(float(np.vdot(T, Bf2)) / n_f2)
        y3d = sorted([abs(float(np.vdot(T, B3d[c])) / n_3d) for c in range(3)], reverse=True)
        y2L = sorted([abs(float(np.vdot(T, B2L[c])) / n_2L) for c in range(3)], reverse=True)
        y1L = sorted([abs(float(np.vdot(T, B1L[c])) / n_1L) for c in range(3)], reverse=True)
        g_e = float(np.sum(T[:24, :24, :24] ** 2))
        m_e = 1.0 - g_e
        return {
            "a3_over_a2": round(c3 / max(c2, 1e-30), 6),
            "dc_y2_over_y1": round(y3d[1] / max(y3d[0], 1e-30), 6),
            "dc_y3_over_y1": round(y3d[2] / max(y3d[0], 1e-30), 6),
            "L_y2_over_y1": round(y2L[1] / max(y2L[0], 1e-30), 6),
            "L_y3_over_y1": round(y2L[2] / max(y2L[0], 1e-30), 6),
            "gauge_E": round(g_e, 6),
            "matter_E": round(m_e, 6),
        }

    p2_res = {"kappa": "0.64", "steps": 2000, "runs": {}}
    save_steps = "45,200,500,1000,2000"
    for prec in (256, 512):
        od = os.path.join(OUT_BASE, f"verifO_54d_k0.64_p{prec}")
        rc, _, err = run_engine([
            "--init-file", init_p,
            "--steps", "2000",
            "--kappa", "0.64",
            "--antisym",
            "--sign-align",
            "--prec", str(prec),
            "--threads", "10",
            "--save-steps", save_steps,
            "--out-dir", od,
        ])
        if rc != 0:
            raise RuntimeError(f"54D Verif O failed p{prec}: {err}")
        snaps = {}
        for st in (45, 200, 500, 1000, 2000):
            T_st = load_normalized_np(os.path.join(od, "states", f"state_tau_{st:06d}.tri2"))
            snaps[str(st)] = measure_54d(T_st)
        p2_res["runs"][str(prec)] = snaps
        s45, s2k = snaps["45"], snaps["2000"]
        print(
            f"[A5-P2] 54D Verif O p={prec} | tau=45: a3/a2={s45['a3_over_a2']} dc={s45['dc_y2_over_y1']} L={s45['L_y2_over_y1']} matE={s45['matter_E']} | "
            f"tau=2000: a3/a2={s2k['a3_over_a2']} dc={s2k['dc_y2_over_y1']} L={s2k['L_y2_over_y1']} matE={s2k['matter_E']}",
            flush=True,
        )
    p2_res["dist_256_512_tau45"] = proj_dist_states(
        os.path.join(OUT_BASE, "verifO_54d_k0.64_p256", "states", "state_tau_000045.tri2"),
        os.path.join(OUT_BASE, "verifO_54d_k0.64_p512", "states", "state_tau_000045.tri2"),
    )
    p2_res["dist_256_512_tau2000"] = proj_dist_states(
        os.path.join(OUT_BASE, "verifO_54d_k0.64_p256", "states", "state_tau_002000.tri2"),
        os.path.join(OUT_BASE, "verifO_54d_k0.64_p512", "states", "state_tau_002000.tri2"),
    )
    print(f"[A5-P2] 256 vs 512 dist: tau=45 -> {p2_res['dist_256_512_tau45']}, tau=2000 -> {p2_res['dist_256_512_tau2000']}", flush=True)
    return p2_res


def main():
    os.makedirs(OUT_BASE, exist_ok=True)
    t0 = time.time()
    p1 = run_part1_K3_7d()
    p2 = run_part2_54d_verifO()
    summary = {
        "elapsed_sec": round(time.time() - t0, 2),
        "part1_K3_7d": p1,
        "part2_54d_verifO": p2,
    }
    with open(os.path.join(OUT_BASE, "summary_A5_rapidI_k3_54d.json"), "w", encoding="utf-8") as f:
        json.dump(summary, f, indent=2, ensure_ascii=False)
    print(f"Done A5 in {summary['elapsed_sec']}s.")


if __name__ == "__main__":
    main()
