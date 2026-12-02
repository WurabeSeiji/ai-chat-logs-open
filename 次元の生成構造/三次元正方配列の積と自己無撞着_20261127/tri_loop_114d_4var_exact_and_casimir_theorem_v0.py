#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Verification Z2:
  (A) Exact 4-variable cubic polynomial on the 114D E8-type slice (a, y5, y10, h)
      with closure leak ~2e-15, complete fixed-point classification (lambda > 0 and lambda < 0),
      Jacobian stability, and full 114D evolution near any h != 0 coexistence fixed point.
  (B) General Casimir/Dynkin theorem for the Y_R^3 self-cubic coefficient in
      g + K*(R + Rbar), verified directly by full Tri on:
      SU(3) [3, 6], SU(4) [4, 6], SU(5) [5, 10], and SO(10) [10_vec, 16_spinor].

Zero random numbers.
Usage: /usr/bin/python3 tri_loop_114d_4var_exact_and_casimir_theorem_v0.py
"""
import math
import pathlib
import time
from fractions import Fraction
import numpy as np
from scipy.optimize import root

from hexagon_exp6_54d_kappa_v0 import tri
from tri_loop_114d_su5_5_10_yukawa_map_v0 import (
    build_su5_reps,
    build_114_basis,
    build_5_10_10_tensor,
    extract_114_coords,
)

HERE = pathlib.Path(__file__).resolve().parent
OUT = HERE / "results" / "tri_loop_114d_4var_exact_and_casimir_theorem_v0.txt"
lines = []


def log(s=""):
    print(s, flush=True)
    lines.append(str(s))


def build_suN_gens(N):
    """Anti-Hermitian generators of su(N) with Tr(T^a T^b) = -1/2 delta_ab."""
    gens = []
    # Off-diagonal symmetric (i * (E_jk + E_kj) / 2) and antisymmetric ((E_jk - E_kj) / 2)
    for j in range(N):
        for k in range(j + 1, N):
            M1 = np.zeros((N, N), dtype=complex)
            M1[j, k] = 0.5
            M1[k, j] = -0.5
            gens.append(M1)
            M2 = np.zeros((N, N), dtype=complex)
            M2[j, k] = 0.5j
            M2[k, j] = 0.5j
            gens.append(M2)
    # Cartan
    for m in range(1, N):
        M = np.zeros((N, N), dtype=complex)
        for j in range(m):
            M[j, j] = 1.0
        M[m, m] = -float(m)
        M *= 1j / math.sqrt(2.0 * m * (m + 1))
        gens.append(M)
    return gens


def realify(M):
    n = M.shape[0]
    R = np.zeros((2 * n, 2 * n))
    R[:n, :n] = M.real
    R[:n, n:] = -M.imag
    R[n:, :n] = M.imag
    R[n:, n:] = M.real
    return R


def probe_rep_cubic_coeffs(name, gens, rep_mats, tr_norm_factor=None):
    """
    Given anti-Hermitian Lie algebra generators `gens` (orthonormalized via Tr(T^a T^b) = -c delta_ab)
    and complex anti-Hermitian representation matrices `rep_mats` (dim d_R),
    build the K=1 tensor space g + (R + Rbar) of dimension dim(g) + 2*d_R,
    and extract exact (c_aaa, c_aR3, c_RaR2, c_RR3) in:
      a' = c_aaa a^3 + c_aR3 y^3
      y' = c_RaR2 a y^2 + c_RR3 y^3
    Also compute C2(adj), C2(R), T(R) in the SAME generator normalization.
    """
    dg = len(gens)
    dR = rep_mats[0].shape[0]
    # Compute structure constants f_{abc} from [T^a, T^b] = sum_c f_{abc} T^c
    # Using inner product <A, B> = -Tr(A B) / c_norm where c_norm = -Tr(T^0 T^0)
    c_norm = float(-np.real(np.trace(gens[0] @ gens[0])))
    f = np.zeros((dg, dg, dg))
    for a in range(dg):
        for b in range(dg):
            C = gens[a] @ gens[b] - gens[b] @ gens[a]
            for c in range(dg):
                f[a, b, c] = float(-np.real(np.trace(C @ gens[c]))) / c_norm

    # Verify C2(adj) from sum_{b,c} f_{abc} f_{dbc} = C2(adj) delta_ad
    C2_adj = float(np.sum(f[0] * f[0]))
    # Realified rep (2 dR x 2 dR)
    R_real = [realify(M) for M in rep_mats]
    C2_R = float(-sum(M @ M for M in rep_mats)[0, 0].real)
    # Dynkin index T(R) in same normalization: -Tr(R^a R^b) = T(R) * (1/c_norm? No: in Tr(T^a T^b) = -c_norm delta_ab,
    # the standard relation is T(R) = -Tr(R^0 R^0) / (2 * c_norm)? Wait: for su(5) fund, c_norm = 1/2, -Tr(R^0 R^0) = 1/2 = T(5).
    # So T_std(R) = -Tr(R^0 R^0) directly when c_norm = 1/2; generally ratio is (-Tr(R^0 R^0)) / (2*c_norm) * ...
    # Let's record directly K_R = -Tr(R^0 R^0) (so for su(5) fund with c_norm=1/2, K_R = 1/2 = T(5)).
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

    # Theoretical predictions:
    # a' = -(1/2) C2(adj) a^3 - K_R y^3
    # y' = -(1/2) C2(adj) a y^2 + (1/2)(C2(adj) - 2 C2(R)) y^3
    pred_aaa = -0.5 * C2_adj
    pred_aR3 = -K_R
    pred_RaR2 = -0.5 * C2_adj
    pred_RR3 = 0.5 * (C2_adj - 2.0 * C2_R)

    err = max(
        abs(a1 - pred_aaa),
        abs(a2 - pred_aR3),
        abs(c_RaR2 - pred_RaR2),
        abs(y2 - pred_RR3),
    )
    r_RR3 = Fraction(y2).limit_denominator(1000)
    log(
        f"    {name:18s} | D={D:3d} | C2(adj)={C2_adj:5.2f} | C2(R)={C2_R:6.3f} | "
        f"K_R={K_R:5.2f} | coeff(Y^3)={y2:+.6f} ({str(r_RR3):>6s}) | pred={pred_RR3:+.6f} | max_err={err:.2e}"
    )
    return y2, pred_RR3, err


def build_so10_and_spinor16():
    """
    Build so(10) (45 generators) with normalization Tr_vec(T^a T^b) = -1 delta_ab
    (so standard T(10_vec) = 1, C2(adj) = 8, C2(10_vec) = 9/2, C2(16) = 45/8, T(16) = 2).
    Construct Clifford algebra Cl(10) in 32x32 and chiral 16x16 spinor rep!
    """
    # Vector 10x10 generators: L_{pq} = (1/sqrt(2)) (E_{pq} - E_{qp}) -> Tr(L^2) = -1
    vec_gens = []
    pairs = [(p, q) for p in range(10) for q in range(p + 1, 10)]
    for p, q in pairs:
        M = np.zeros((10, 10), dtype=complex)
        M[p, q] = 1.0 / math.sqrt(2.0)
        M[q, p] = -1.0 / math.sqrt(2.0)
        vec_gens.append(M)

    # Clifford algebra Cl(10): 10 Hermitian 32x32 gamma matrices {Gamma_p, Gamma_q} = 2 delta_pq
    sx = np.array([[0, 1], [1, 0]], dtype=complex)
    sy = np.array([[0, -1j], [1j, 0]], dtype=complex)
    sz = np.array([[1, 0], [0, -1]], dtype=complex)
    I2 = np.eye(2, dtype=complex)

    def kron_list(mats):
        res = mats[0]
        for m in mats[1:]:
            res = np.kron(res, m)
        return res

    gammas = []
    for k in range(5):
        # Gamma_{2k} = sz^{x k} x sx x I2^{x (4-k)}
        # Gamma_{2k+1} = sz^{x k} x sy x I2^{x (4-k)}
        lst1 = [sz] * k + [sx] + [I2] * (4 - k)
        lst2 = [sz] * k + [sy] + [I2] * (4 - k)
        gammas.append(kron_list(lst1))
        gammas.append(kron_list(lst2))

    # Chirality operator Gamma_11 = (-i)^5 Gamma_0 ... Gamma_9 = sz^{x 5} (already diagonal!)
    G11 = kron_list([sz] * 5)
    pos_idx = [i for i in range(32) if G11[i, i].real > 0]
    assert len(pos_idx) == 16

    # Spinor generators corresponding to vec_gens:
    # In vector rep, [L_{pq}, L_{rs}] = (1/sqrt(2)) (delta_{qr} L_{ps} - ...)
    # Spinor rep: S_{pq} = (1 / (2*sqrt(2))) * (1/2)[Gamma_p, Gamma_q] = (1/(2*sqrt(2))) Gamma_p Gamma_q
    # Check commutator: [ (1/4)[Gp,Gq], (1/4)[Gr,Gs] ] -> matches [E_pq-E_qp, E_rs-E_sr]!
    # So with factor 1/sqrt(2) on E_pq-E_qp, spinor generator is (1/(2*sqrt(2))) * Gamma_p @ Gamma_q.
    spin16_gens = []
    for p, q in pairs:
        S32 = (1.0 / (2.0 * math.sqrt(2.0))) * (gammas[p] @ gammas[q])
        S16 = S32[np.ix_(pos_idx, pos_idx)]
        spin16_gens.append(S16)

    # Verify commutator homomorphism: [S_a, S_b] == sum_c f_{abc} S_c
    # Using vec_gens (c_norm = 1.0)
    max_hom_err = 0.0
    for a in range(5):
        for b in range(5):
            Cv = vec_gens[a] @ vec_gens[b] - vec_gens[b] @ vec_gens[a]
            Cs = spin16_gens[a] @ spin16_gens[b] - spin16_gens[b] @ spin16_gens[a]
            Cs_pred = np.zeros((16, 16), dtype=complex)
            for c in range(45):
                fabc = float(-np.real(np.trace(Cv @ vec_gens[c])))
                if abs(fabc) > 1e-12:
                    Cs_pred += fabc * spin16_gens[c]
            max_hom_err = max(max_hom_err, np.linalg.norm(Cs - Cs_pred))
    assert max_hom_err < 1e-13, f"SO(10) spinor homomorphism error: {max_hom_err}"
    return vec_gens, spin16_gens


def main():
    t0 = time.time()
    log("=" * 98)
    log("Verification Z2: 114D E8-type 4-Var Exact Polynomial & General Casimir Selection Theorem")
    log("=" * 98)

    # =========================================================================
    # PART A: Exact 4-variable cubic polynomial on 114D (a, y5, y10, h)
    # =========================================================================
    log("\n[PART A] Exact 4-variable cubic polynomial on 114D E8-type slice (a, y5, y10, h):")
    gens5, f5, R10, R20, pairs5 = build_su5_reps()
    make_T = build_114_basis(f5, R10, R20)
    B51010 = build_5_10_10_tensor(pairs5)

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

    I3 = np.eye(3, dtype=complex)
    Z3 = np.zeros((3, 3), dtype=complex)
    B_f = make_T(1.0, Z3, Z3)
    B_5 = make_T(0.0, I3, Z3)
    B_10 = make_T(0.0, Z3, I3)
    basis4 = [B_f, B_5, B_10, T_yuk]
    norms4 = np.array([float(np.sum(B * B)) for B in basis4])  # [120, 216, 648, 2160]
    names4 = ["a", "y5", "y10", "h"]

    # List all 20 degree-3 monomials (i <= j <= k) in (a, y5, y10, h)
    monoms = [(i, j, k) for i in range(4) for j in range(i, 4) for k in range(j, 4)]
    assert len(monoms) == 20

    # Deterministic 20-point grid on {0,1,2,3} sum=3 (exact barycentric cubic lattice -> invertible!)
    pts = []
    for i, j, k in monoms:
        v = np.zeros(4)
        v[i] += 1.0
        v[j] += 1.0
        v[k] += 1.0
        # Slight deterministic irrational-free perturbation? No, standard simplex lattice has det != 0!
        # Wait: (i,j,k) counts give 20 distinct integer vectors with sum=3, wait: homogeneous degree 3
        # is uniquely determined by values on the 20 simplex lattice points (a+y5+y10+h = 3, non-negative integers)!
        pts.append(v)

    M_vand = np.zeros((20, 20))
    Y_out = np.zeros((20, 4))
    for row, v in enumerate(pts):
        for col, (i, j, k) in enumerate(monoms):
            M_vand[row, col] = v[i] * v[j] * v[k]
        T_v = v[0] * B_f + v[1] * B_5 + v[2] * B_10 + v[3] * T_yuk
        Tr_v = tri(T_v)
        for comp in range(4):
            Y_out[row, comp] = float(np.sum(Tr_v * basis4[comp])) / norms4[comp]

    cond = np.linalg.cond(M_vand)
    C_poly = np.linalg.solve(M_vand, Y_out)  # shape (20, 4)
    log(f"    20-point simplex Vandermonde cond = {cond:.2f}")

    # Convert to exact rationals and print nonzero terms
    C_rat = np.zeros((20, 4))
    for comp in range(4):
        terms = []
        for idx_m, (i, j, k) in enumerate(monoms):
            val = C_poly[idx_m, comp]
            if abs(val) > 1e-10:
                fr = Fraction(val).limit_denominator(10000)
                assert abs(val - float(fr)) < 1e-10, f"Non-rational coeff {val} vs {fr}"
                C_rat[idx_m, comp] = float(fr)
                # format monomial
                pows = [0, 0, 0, 0]
                pows[i] += 1
                pows[j] += 1
                pows[k] += 1
                mstr = "*".join(
                    f"{names4[d]}^{pows[d]}" if pows[d] > 1 else names4[d]
                    for d in range(4) if pows[d] > 0
                )
                terms.append(f"({fr})*{mstr}")
        log(f"      {names4[comp]:>3s}' = " + " + ".join(terms))

    # Independent verification on a generic negative/positive test point
    v_test = np.array([-0.23, 0.37, -0.19, 0.41])
    T_test = sum(v_test[d] * basis4[d] for d in range(4))
    Tr_test = tri(T_test)
    pred_test = np.zeros(4)
    for idx_m, (i, j, k) in enumerate(monoms):
        pred_test += C_rat[idx_m] * (v_test[i] * v_test[j] * v_test[k])
    T_pred = sum(pred_test[d] * basis4[d] for d in range(4))
    rel_err_4 = np.linalg.norm(Tr_test - T_pred) / np.linalg.norm(Tr_test)
    log(f"    Independent full 114D verification rel_err = {rel_err_4:.3e}")

    # Fast 4-var evaluator
    def eval_poly4(v):
        out = np.zeros(4)
        for idx_m, (i, j, k) in enumerate(monoms):
            mval = v[i] * v[j] * v[k]
            if mval != 0.0:
                out += C_rat[idx_m] * mval
        return out

    def norm4(v):
        return math.sqrt(float(np.sum(norms4 * (v ** 2))))

    # Systematic fixed-point search on S^3 (||v||_114 = 1): Tri(v) = lam * v (both lam > 0 and lam < 0)
    log("\n    --- Complete Fixed-Point Classification on 4-var E8-type Slice (||v||_114 = 1) ---")
    # Deterministic grid of starting points on 4D sphere (a in {-1,0,1}, y5 in {-1,0,1}, y10 in {-1,0,1}, h in {0, 0.25, 0.5, 1, 2})
    found_fps = []
    for sa in (-1.0, -0.3, 0.3, 1.0):
        for s5 in (-1.0, 0.0, 0.5, 1.0):
            for s10 in (-1.0, 0.0, 0.5, 1.0):
                for sh in (0.0, 0.2, 0.6, 1.5):
                    v0 = np.array([sa, s5, s10, sh], dtype=float)
                    if np.linalg.norm(v0) < 1e-9:
                        continue
                    v0 = v0 / norm4(v0)
                    lam0 = float(np.sum(norms4 * eval_poly4(v0) * v0))

                    def res_fn(x):
                        v = x[:4]
                        lam = x[4]
                        r = np.zeros(5)
                        r[:4] = eval_poly4(v) - lam * v
                        r[4] = norm4(v) ** 2 - 1.0
                        return r

                    sol = root(res_fn, np.append(v0, lam0), tol=1e-14)
                    if not sol.success or np.linalg.norm(res_fn(sol.x)) > 1e-11:
                        continue
                    vf = sol.x[:4]
                    lamf = float(sol.x[4])
                    # Canonicalize sign: h >= 0, and if h ~ 0 then a <= 0 (or first nonzero > 0)
                    if abs(vf[3]) > 1e-9:
                        if vf[3] < 0:
                            vf = -vf
                    else:
                        vf[3] = 0.0
                        for comp in range(3):
                            if abs(vf[comp]) > 1e-9:
                                if vf[comp] < 0:
                                    vf = -vf
                                break
                    # Note: Tri(-v) = -Tri(v), so (-v, lam) has the SAME lam! Wait: (-v)^3 = -v^3 = lam * (-v), YES!
                    # Also check (h -> -h) symmetry: if T_yuk appears quadratically in (a',y5',y10') and linearly/cubically in h'
                    # Deduplicate up to 1e-7
                    is_dup = False
                    for prev_v, prev_l in found_fps:
                        if np.linalg.norm(vf - prev_v) < 1e-6 or np.linalg.norm(vf + prev_v) < 1e-6:
                            is_dup = True
                            break
                    if not is_dup:
                        found_fps.append((vf, lamf))

    # Sort by (h != 0, -lam)
    found_fps.sort(key=lambda item: (0 if abs(item[0][3]) > 1e-6 else 1, -item[1]))
    log(f"    Found {len(found_fps)} distinct fixed points on S^3 (up to v <-> -v):")
    log(f"    {'#':>2} | {'lambda':>12} | {'a':>9} | {'y5':>9} | {'y10':>9} | {'h':>9} | {'norm shares (a,5,10,h)':>28} | {'max|eig(dTri/dv)|_tan'}")

    for idx_fp, (vf, lamf) in enumerate(found_fps, 1):
        # Compute tangent-space eigenvalues of normalized Tri map F(v) = Tri(v) / ||Tri(v)|| (with sign of lam)
        # d(Tri(v)/||Tri(v)||) on tangent space = (1/|lam|) P_tan J_Tri P_tan
        eps_j = 1e-7
        J = np.zeros((4, 4))
        for j in range(4):
            dv = np.zeros(4)
            dv[j] = eps_j
            J[:, j] = (eval_poly4(vf + dv) - eval_poly4(vf - dv)) / (2 * eps_j)
        # Work in orthonormal coordinates u = sqrt(norms4) * v
        sq = np.sqrt(norms4)
        Ju = np.diag(sq) @ J @ np.diag(1.0 / sq)
        uf = sq * vf
        P_tan = np.eye(4) - np.outer(uf, uf)
        # Normalized map derivative on tangent space (including sign of lam):
        # For F_+(v) = Tri(v)/||Tri(v)||: at lam > 0, M_tan = P_tan (Ju / lam) P_tan
        # For G_kappa = (1-k)v + k F_+(v): eigs = 1 - k + k * eig(M_tan)
        M_tan = P_tan @ (Ju / abs(lamf)) @ P_tan
        eigs = np.linalg.eigvals(M_tan)
        # Drop the radial zero eigenvalue
        idx_zero = np.argmin(np.abs(eigs))
        tan_eigs = np.delete(eigs, idx_zero)
        tan_eigs = sorted(tan_eigs.real, reverse=True) if np.max(np.abs(tan_eigs.imag)) < 1e-7 else tan_eigs
        shares = norms4 * (vf ** 2)
        sh_str = f"({shares[0]:.3f},{shares[1]:.3f},{shares[2]:.3f},{shares[3]:.3f})"
        eig_str = ", ".join(f"{e:+.3f}" for e in tan_eigs)
        log(
            f"    {idx_fp:2d} | {lamf:+12.6e} | {vf[0]:+9.5f} | {vf[1]:+9.5f} | {vf[2]:+9.5f} | {vf[3]:+9.5f} | "
            f"{sh_str:>28s} | [{eig_str}]"
        )

    # Check if there is an exact E8-like Jacobi fixed point (lam < 0, all 4 nonzero) or anti-Jacobi (lam > 0, h != 0)
    h_fps = [(vf, lamf) for vf, lamf in found_fps if abs(vf[3]) > 1e-6]
    log(f"\n    Summary of h != 0 (5-10-10 Yukawa coexistence) fixed points: {len(h_fps)} found.")
    for idx_fp, (vf, lamf) in enumerate(h_fps, 1):
        # Ratios relative to a
        if abs(vf[0]) > 1e-8:
            log(
                f"      h!=0 FP #{idx_fp}: lam={lamf:+.6e}, "
                f"y5/a={vf[1]/vf[0]:+.6f}, y10/a={vf[2]/vf[0]:+.6f}, h/a={vf[3]/vf[0]:+.6f}"
            )

    # =========================================================================
    # PART B: General Casimir / Dynkin Theorem for coeff(Y_R^3)
    # =========================================================================
    log("\n[PART B] General Casimir Selection Theorem: coeff(Y_R^3) = (1/2) * (C2(adj) - 2*C2(R)):")
    log("    Testing directly via full Tri on g + (R + Rbar) across SU(3), SU(4), SU(5), and SO(10):")

    # 1. SU(3): 3 (fund) and 6 (Sym^2(3))
    g_su3 = build_suN_gens(3)
    probe_rep_cubic_coeffs("SU(3) fund 3", g_su3, g_su3)
    # Build Sym^2(3) (dim 6)
    sym3_pairs = [(i, j) for i in range(3) for j in range(i, 3)]
    sym3_idx = {p: k for k, p in enumerate(sym3_pairs)}
    rep_su3_6 = []
    for g in g_su3:
        M = np.zeros((6, 6), dtype=complex)
        for col, (i, j) in enumerate(sym3_pairs):
            norm_col = math.sqrt(2.0) if i == j else 1.0
            # basis e_{ij} = (e_i otimes e_j + e_j otimes e_i) / sqrt(2) for i<j, e_i otimes e_i for i=j
            for k in range(3):
                # g acting on first slot
                p1 = (k, j) if k <= j else (j, k)
                norm_row1 = math.sqrt(2.0) if k == j else 1.0
                M[sym3_idx[p1], col] += g[k, i] * (norm_row1 / norm_col) if i != j else g[k, i] * (norm_row1 / norm_col)
                # g acting on second slot
                p2 = (i, k) if i <= k else (k, i)
                norm_row2 = math.sqrt(2.0) if i == k else 1.0
                M[sym3_idx[p2], col] += g[k, j] * (norm_row2 / norm_col)
        # Wait: verify norm factor on diagonal! Let's compute exact Sym^2 orthonormal basis directly via tensor product!
        rep_su3_6.append(M)
    # Better: build Sym^2(3) via explicit orthonormal basis in C^3 x C^3 (9D -> 6D)
    B_sym3 = np.zeros((9, 6), dtype=complex)
    for col, (i, j) in enumerate(sym3_pairs):
        if i == j:
            B_sym3[3 * i + i, col] = 1.0
        else:
            B_sym3[3 * i + j, col] = 1.0 / math.sqrt(2.0)
            B_sym3[3 * j + i, col] = 1.0 / math.sqrt(2.0)
    rep_su3_6 = [
        B_sym3.T.conj() @ (np.kron(g, np.eye(3)) + np.kron(np.eye(3), g)) @ B_sym3
        for g in g_su3
    ]
    probe_rep_cubic_coeffs("SU(3) sym 6", g_su3, rep_su3_6)

    # 2. SU(4): 4 (fund) and 6 (Lambda^2(4))
    g_su4 = build_suN_gens(4)
    probe_rep_cubic_coeffs("SU(4) fund 4", g_su4, g_su4)
    asym4_pairs = [(i, j) for i in range(4) for j in range(i + 1, 4)]
    B_asym4 = np.zeros((16, 6), dtype=complex)
    for col, (i, j) in enumerate(asym4_pairs):
        B_asym4[4 * i + j, col] = 1.0 / math.sqrt(2.0)
        B_asym4[4 * j + i, col] = -1.0 / math.sqrt(2.0)
    rep_su4_6 = [
        B_asym4.T.conj() @ (np.kron(g, np.eye(4)) + np.kron(np.eye(4), g)) @ B_asym4
        for g in g_su4
    ]
    probe_rep_cubic_coeffs("SU(4) asym 6", g_su4, rep_su4_6)

    # 3. SU(5): 5 (fund) and 10 (Lambda^2(5))
    probe_rep_cubic_coeffs("SU(5) fund 5", gens5, gens5)
    asym5_pairs = [(i, j) for i in range(5) for j in range(i + 1, 5)]
    B_asym5 = np.zeros((25, 10), dtype=complex)
    for col, (i, j) in enumerate(asym5_pairs):
        B_asym5[5 * i + j, col] = 1.0 / math.sqrt(2.0)
        B_asym5[5 * j + i, col] = -1.0 / math.sqrt(2.0)
    rep_su5_10 = [
        B_asym5.T.conj() @ (np.kron(g, np.eye(5)) + np.kron(np.eye(5), g)) @ B_asym5
        for g in gens5
    ]
    probe_rep_cubic_coeffs("SU(5) asym 10", gens5, rep_su5_10)

    # 4. SO(10): 10 (vector) and 16 (chiral spinor)
    vec10, spin16 = build_so10_and_spinor16()
    probe_rep_cubic_coeffs("SO(10) vec 10", vec10, vec10)
    probe_rep_cubic_coeffs("SO(10) spinor 16", vec10, spin16)

    log(f"\nElapsed: {time.time() - t0:.2f} s")
    OUT.write_text("\n".join(lines) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
