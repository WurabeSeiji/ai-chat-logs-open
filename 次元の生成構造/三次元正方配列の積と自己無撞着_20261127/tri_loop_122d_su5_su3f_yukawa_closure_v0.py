#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Verification Z5: 122D = su(5) [24] + su(3)_F [8] + (5,3)+(5bar,3bar) [30] + (10,3bar)+(10bar,3) [60]
Tests whether adding the family gauge algebra su(3)_F (8D) to the 114D space:
  (1) closes strictly on the 5-variable E8-type slice (a_G, a_F, y5, y10, h),
  (2) stabilizes the h != 0 (5-10-10 Yukawa coexistence) fixed point (Jacobi or anti-Jacobi),
  (3) reveals the exact algebraic role of su(3)_F in E8 -> SU(5) x SU(3)_F.

Note on family representations for E8-type Yukawa 5_c 10_d 10_e eps_{cde}:
  - Under SU(3)_F, eps_{cde} is invariant when ALL THREE indices (5, 10, 10) transform in the SAME rep 3 (or 3bar):
    det(U) = 1 => eps_{cde} (U v5)_c (U v10)_d (U v10)_e = eps_{cde} v5_c v10_d v10_e!
  - Let's verify SU(3)_F invariance of T_yuk for (5,3) + (10,3) (both in fund 3 of SU(3)_F)!

Zero random numbers.
Usage: /usr/bin/python3 tri_loop_122d_su5_su3f_yukawa_closure_v0.py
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
    build_5_10_10_tensor,
)
from tri_loop_114d_4var_exact_and_casimir_theorem_v0 import build_suN_gens, realify

HERE = pathlib.Path(__file__).resolve().parent
OUT = HERE / "results" / "tri_loop_122d_su5_su3f_yukawa_closure_v0.txt"
lines = []


def log(s=""):
    print(s, flush=True)
    lines.append(str(s))


def main():
    t0 = time.time()
    log("=" * 98)
    log("Verification Z5: 122D su(5) + su(3)_F + (5,3) + (10,3) + T_yuk Exact 5-Var Closure & Stability")
    log("=" * 98)

    # 1. Build su(5) (24) and su(3)_F (8)
    gens5, f5, R10, R20, pairs5 = build_su5_reps()
    gens3 = build_suN_gens(3)  # 8 anti-Hermitian 3x3 matrices, Tr(T^a T^b) = -1/2 delta_ab
    f3 = np.zeros((8, 8, 8))
    for a in range(8):
        for b in range(8):
            C = gens3[a] @ gens3[b] - gens3[b] @ gens3[a]
            for c in range(8):
                f3[a, b, c] = -2.0 * np.real(np.trace(C @ gens3[c]))

    # Index layout of 122D:
    #   0..23   : su(5) [24]
    #   24..31  : su(3)_F [8]
    #   32..61  : (5, 3) + (5bar, 3bar) [30 = 3 x 10]
    #   62..121 : (10, 3) + (10bar, 3bar) [60 = 3 x 20]
    D = 122

    # Build basis tensors: B_G (su5), B_F (su3_F), B_5 (su5-5), B_10 (su5-10),
    #                      B_F5 (su3_F-5), B_F10 (su3_F-10), T_yuk (5-10-10)
    # Wait: (su3_F acting on 5) and (su3_F acting on 10) could have independent couplings yF5, yF10!
    # Let's include BOTH B_F5 and B_F10 (7-basis test first!) to check exact closure leak!

    B_G = np.zeros((D, D, D))
    B_G[:24, :24, :24] = f5

    B_F = np.zeros((D, D, D))
    B_F[24:32, 24:32, 24:32] = f3

    B_5 = np.zeros((D, D, D))
    for c in range(3):
        oc = 32 + 10 * c
        for g in range(24):
            M = -R10[g]
            B_5[g, oc:oc + 10, oc:oc + 10] = M
            B_5[oc:oc + 10, oc:oc + 10, g] = M
            B_5[oc:oc + 10, g, oc:oc + 10] = -M

    B_10 = np.zeros((D, D, D))
    for c in range(3):
        oc = 62 + 20 * c
        for g in range(24):
            M = -R20[g]
            B_10[g, oc:oc + 20, oc:oc + 20] = M
            B_10[oc:oc + 20, oc:oc + 20, g] = M
            B_10[oc:oc + 20, g, oc:oc + 20] = -M

    # su(3)_F action on (5,3) [30 real dims]:
    # In our layout, generation c has realified 10-vector (Re 5_c [5], Im 5_c [5]).
    # Complex matrix action (T_F^a)_{cd} on 5_d: Re + i Im -> block (c, d) is realify((T_F^a)_{cd} * I_5)!
    def make_family_block(gens_F, n_c):
        """Return list of 8 real (3*2*n_c x 3*2*n_c) antisymmetric matrices representing su(3)_F on (C^{n_c} x C^3)."""
        mats = []
        I_n = np.eye(n_c)
        for gf in gens_F:
            M = np.zeros((6 * n_c, 6 * n_c))
            for c in range(3):
                oc = 2 * n_c * c
                for d in range(3):
                    od = 2 * n_c * d
                    gr, gi = gf[c, d].real, gf[c, d].imag
                    if gr == 0.0 and gi == 0.0:
                        continue
                    # realify( (gr + i gi) * I_n )
                    blk = np.zeros((2 * n_c, 2 * n_c))
                    blk[:n_c, :n_c] = gr * I_n
                    blk[:n_c, n_c:] = -gi * I_n
                    blk[n_c:, :n_c] = gi * I_n
                    blk[n_c:, n_c:] = gr * I_n
                    M[oc:oc + 2 * n_c, od:od + 2 * n_c] = blk
            mats.append(M)
        return mats

    RF5 = make_family_block(gens3, 5)
    RF10 = make_family_block(gens3, 10)

    # Verify RF5, RF10 are antisymmetric and satisfy su(3)_F commutation relations
    for name, RF in [("RF5", RF5), ("RF10", RF10)]:
        asym_e = max(np.linalg.norm(M + M.T) for M in RF)
        C01 = RF[0] @ RF[1] - RF[1] @ RF[0]
        C01_p = sum(f3[0, 1, c] * RF[c] for c in range(8))
        hom_e = np.linalg.norm(C01 - C01_p)
        log(f"    {name} check: antisym_err={asym_e:.2e}, hom_err={hom_e:.2e}")

    B_F5 = np.zeros((D, D, D))
    for a in range(8):
        M = -RF5[a]
        B_F5[24 + a, 32:62, 32:62] = M
        B_F5[32:62, 32:62, 24 + a] = M
        B_F5[32:62, 24 + a, 32:62] = -M

    B_F10 = np.zeros((D, D, D))
    for a in range(8):
        M = -RF10[a]
        B_F10[24 + a, 62:122, 62:122] = M
        B_F10[62:122, 62:122, 24 + a] = M
        B_F10[62:122, 24 + a, 62:122] = -M

    # T_yuk on 32..61 (5) and 62..121 (10)
    B51010 = build_5_10_10_tensor(pairs5)
    T_yuk = np.zeros((D, D, D))
    eps3 = [(0, 1, 2, 1.0), (1, 2, 0, 1.0), (2, 0, 1, 1.0),
            (0, 2, 1, -1.0), (2, 1, 0, -1.0), (1, 0, 2, -1.0)]
    for c, d, e, sgn in eps3:
        o5 = 32 + 10 * c
        o10d = 62 + 20 * d
        o10e = 62 + 20 * e
        T_yuk[o5:o5 + 10, o10d:o10d + 20, o10e:o10e + 20] += sgn * B51010
        T_yuk[o10d:o10d + 20, o10e:o10e + 20, o5:o5 + 10] += sgn * B51010.transpose(1, 2, 0)
        T_yuk[o10e:o10e + 20, o5:o5 + 10, o10d:o10d + 20] += sgn * B51010.transpose(2, 0, 1)

    basis7 = [B_G, B_F, B_5, B_10, B_F5, B_F10, T_yuk]
    names7 = ["aG", "aF", "y5", "y10", "z5", "z10", "h"]
    norms7 = np.array([float(np.sum(B * B)) for B in basis7])
    log("    7-var basis norms: " + ", ".join(f"{n}={v:.1f}" for n, v in zip(names7, norms7)))

    # Check mutual orthogonality of the 7 basis tensors
    G7 = np.array([[float(np.sum(A * B)) for B in basis7] for A in basis7])
    off_diag = np.linalg.norm(G7 - np.diag(np.diag(G7)))
    log(f"    7-var basis off-diagonal Gram norm = {off_diag:.2e}")

    # Test closure on generic 7-var point!
    v_test = np.array([-0.17, -0.21, 0.31, -0.23, 0.19, -0.13, 0.27])
    T_test = sum(v_test[d] * basis7[d] for d in range(7))
    Tr_test = tri(T_test)
    proj7 = sum((float(np.sum(Tr_test * basis7[d])) / norms7[d]) * basis7[d] for d in range(7))
    leak7 = np.linalg.norm(Tr_test - proj7) / np.linalg.norm(Tr_test)
    log(f"    7-var 122D slice (aG, aF, y5, y10, z5, z10, h) closure leak = {leak7:.3e}")

    # Extract exact 7-var cubic polynomial? 7 vars degree 3 has C(9,3) = 84 monomials (would take ~40s).
    # Even better: check if the 5-var unified-family slice (z5 = y5? No, z5 and z10 are su3_F couplings)
    # Wait: test if 5-var slice with z5 = z10 = zF (or z5=y5, z10=y10) closes!
    for label, v5t in [
        ("equal-z (z5=z10)", np.array([-0.17, -0.21, 0.31, -0.23, 0.19, 0.19, 0.27])),
        ("locked (z5=y5, z10=y10)", np.array([-0.17, -0.21, 0.31, -0.23, 0.31, -0.23, 0.27])),
    ]:
        T_t = sum(v5t[d] * basis7[d] for d in range(7))
        Tr_t = tri(T_t)
        c_out = [float(np.sum(Tr_t * basis7[d])) / norms7[d] for d in range(7)]
        log(f"    Probe [{label}]: out = " + ", ".join(f"{n}'={v:+.5f}" for n, v in zip(names7, c_out)))

    # Let's extract the EXACT 7-var polynomial! 84 calls? No, use symmetry:
    # By Z2 gradings of the 7 basis tensors:
    #   aG, aF are even; y5, z5 have 2 legs in 5; y10, z10 have 2 legs in 10; h has 1 leg in 5, 2 in 10.
    #   Wait: parity of #legs in (5) and (10):
    #     - aG', aF' can ONLY have monomials with even h-power AND matching block connectivity!
    #     - Actually, 84 calls on 122D is only ~35 seconds, OR we can test direct 122D evolution & Newton FP search
    #       on the 7-var slice using just 7+1 = 8 Tri calls per Jacobian! Wait: 84 calls gives the EXACT rational
    #       polynomial ONCE AND FOR ALL with zero ambiguity! Let's check time for 1 Tri call first!
    t1 = time.time()
    _ = tri(T_test)
    dt_tri = time.time() - t1
    log(f"    Single 122D Tri call time = {dt_tri:.3f} s (84 calls ~ {84*dt_tri:.1f} s)")

    # Use direct fast 7-var polynomial extraction via ONLY the symmetry-allowed monomials!
    # Wait: count allowed monomials!
    # Leg-count parity in sector 5 (mod 2): B_G(0), B_F(0), B_5(2->0), B_10(0), B_F5(2->0), B_F10(0), T_yuk(1)
    # -> h MUST appear with EVEN power in (aG', aF', y5', y10', z5', z10') and ODD power in h'!
    # Even simpler: total #monomials with h^0 is C(6+3-1,3)=56, with h^1 is C(6+2-1,2)=21, with h^2 is 6, with h^3 is 1 -> 84.
    # Let's check dt_tri: if < 0.6s, 84 calls is < 50s, totally fine!
    # Actually, let's build the 84-point simplex lattice and extract the exact 7-var rational polynomial!
    monoms7 = [(i, j, k) for i in range(7) for j in range(i, 7) for k in range(j, 7)]
    assert len(monoms7) == 84
    M_v = np.zeros((84, 84))
    Y_v = np.zeros((84, 7))
    for row, (i, j, k) in enumerate(monoms7):
        v = np.zeros(7)
        v[i] += 1.0
        v[j] += 1.0
        v[k] += 1.0
        for col, (a, b, c) in enumerate(monoms7):
            M_v[row, col] = v[a] * v[b] * v[c]
        T_v = v[i] * basis7[i]
        if j != i:
            T_v = T_v + v[j] * basis7[j]
        if k != i and k != j:
            T_v = T_v + v[k] * basis7[k]
        # Wait: cleaner & bug-free:
        T_v = sum(v[d] * basis7[d] for d in range(7) if v[d] != 0.0)
        Tr_v = tri(T_v)
        for comp in range(7):
            Y_v[row, comp] = float(np.sum(Tr_v * basis7[comp])) / norms7[comp]

    C_poly7 = np.linalg.solve(M_v, Y_v)
    C_rat7 = np.zeros((84, 7))
    log("\n    --- Exact 7-Variable 122D Rational Cubic Polynomial ---")
    for comp in range(7):
        terms = []
        for idx_m, (i, j, k) in enumerate(monoms7):
            val = C_poly7[idx_m, comp]
            if abs(val) > 1e-9:
                fr = Fraction(val).limit_denominator(10000)
                assert abs(val - float(fr)) < 1e-9, f"Non-rational {val} vs {fr}"
                C_rat7[idx_m, comp] = float(fr)
                pows = [0] * 7
                pows[i] += 1; pows[j] += 1; pows[k] += 1
                mstr = "*".join(
                    f"{names7[d]}^{pows[d]}" if pows[d] > 1 else names7[d]
                    for d in range(7) if pows[d] > 0
                )
                terms.append(f"({fr})*{mstr}")
        log(f"      {names7[comp]:>3s}' = " + " + ".join(terms))

    # Verify exact polynomial on v_test
    pred7 = np.zeros(7)
    for idx_m, (i, j, k) in enumerate(monoms7):
        pred7 += C_rat7[idx_m] * (v_test[i] * v_test[j] * v_test[k])
    T_pred7 = sum(pred7[d] * basis7[d] for d in range(7))
    rel_err7 = np.linalg.norm(Tr_test - T_pred7) / np.linalg.norm(Tr_test)
    log(f"    Independent full 122D verification rel_err = {rel_err7:.3e}")

    # Fast evaluator & fixed-point search focusing on h != 0 coexistence fixed points (and Jacobi E8-like FP!)
    def eval_p7(v):
        out = np.zeros(7)
        for idx_m, (i, j, k) in enumerate(monoms7):
            mv = v[i] * v[j] * v[k]
            if mv != 0.0:
                out += C_rat7[idx_m] * mv
        return out

    def norm7(v):
        return math.sqrt(float(np.sum(norms7 * (v ** 2))))

    log("\n    --- Search for h != 0 (5-10-10 Yukawa + su(3)_F Coexistence) Fixed Points on S^6 ---")
    fps_h = []
    # Deterministic seeds targeting E8-like Jacobi (all signs coherent) and anti-Jacobi (mixed signs)
    seed_list = []
    for saG in (-1.0, 1.0):
        for saF in (-1.0, 0.0, 1.0):
            for sy5 in (-1.0, 1.0):
                for sy10 in (-1.0, 1.0):
                    for sz in (-1.0, 1.0):
                        for sh in (0.5, 1.5):
                            seed_list.append(np.array([saG, saF, sy5, sy10, sz * sy5, sz * sy10, sh], dtype=float))

    for v0 in seed_list:
        v0 = v0 / norm7(v0)
        lam0 = float(np.sum(norms7 * eval_p7(v0) * v0))
        def res_fn(x):
            v = x[:7]
            lam = x[7]
            r = np.zeros(8)
            r[:7] = eval_p7(v) - lam * v
            r[7] = norm7(v) ** 2 - 1.0
            return r
        sol = root(res_fn, np.append(v0, lam0), tol=1e-13)
        if not sol.success or np.linalg.norm(res_fn(sol.x)) > 1e-10:
            continue
        vf = sol.x[:7]
        lamf = float(sol.x[7])
        if abs(vf[6]) < 1e-6 or abs(vf[1]) < 1e-6:
            continue  # focus on genuinely new 122D (aF != 0 AND h != 0) fixed points!
        if vf[6] < 0:
            vf = -vf
        dup = False
        for pv, pl in fps_h:
            if np.linalg.norm(vf - pv) < 1e-5 or np.linalg.norm(vf + pv) < 1e-5:
                dup = True
                break
        if not dup:
            fps_h.append((vf, lamf))

    fps_h.sort(key=lambda item: -item[1])
    log(f"    Found {len(fps_h)} distinct 122D fixed points with BOTH aF != 0 and h != 0:")
    sq7 = np.sqrt(norms7)
    for idx_fp, (vf, lamf) in enumerate(fps_h, 1):
        # Tangent Jacobian
        eps_j = 1e-7
        J = np.zeros((7, 7))
        for j in range(7):
            dv = np.zeros(7); dv[j] = eps_j
            J[:, j] = (eval_p7(vf + dv) - eval_p7(vf - dv)) / (2 * eps_j)
        Ju = np.diag(sq7) @ J @ np.diag(1.0 / sq7)
        uf = sq7 * vf
        P = np.eye(7) - np.outer(uf, uf)
        M = P @ (Ju / abs(lamf)) @ P
        eigs = np.linalg.eigvals(M)
        idx0 = np.argmin(np.abs(eigs))
        te = np.delete(eigs, idx0)
        max_re = float(np.max(te.real))
        min_re = float(np.min(te.real))
        shares = norms7 * (vf ** 2)
        sh_str = ",".join(f"{s:.3f}" for s in shares)
        # Check if ALL tangent eigs have Re < 1 (for F_+ if lam>0, or F_- = -Tri/||Tri|| if lam<0!)
        # Note: for lam < 0, F_-(v) = -Tri(v)/||Tri(v)|| has derivative -M = -P(Ju/|lam|)P, so its eigs are -te!
        if lamf > 0:
            st = "STABLE(G_k)" if max_re < 1.0 - 1e-7 else f"SADDLE(max_re={max_re:+.2f})"
        else:
            max_re_neg = float(np.max((-te).real))
            st = "STABLE(F_-)" if max_re_neg < 1.0 - 1e-7 else f"SADDLE_J(max_re={max_re_neg:+.2f})"
        log(
            f"    #{idx_fp:2d} | lam={lamf:+.5e} | shares=({sh_str}) | "
            f"re(eigs)=[{min_re:+.2f}..{max_re:+.2f}] | {st}"
        )

    log(f"\nElapsed: {time.time() - t0:.2f} s")
    OUT.write_text("\n".join(lines) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
