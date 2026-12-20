#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Hexagon paper, experiment 11 (2026-12-21): the tangent operator of the 54-dimensional crystal U* on the
10-dimensional su(5)-invariant subspace, in exact rational arithmetic.  No random numbers, no floating point
in the result (floating point is used only for two side checks, marked as such).

Purpose.  Proposition 11.1 of the paper uses two multipliers, 33/16 (8 directions) and -21/8 (1 direction),
which experiments 10 and 10b obtained in double precision (agreement 1e-15).  The AI review by XSci of v4
pointed out that the basis tensors are explicit and Tri is a polynomial with rational coefficients, so the
operator can be computed exactly.  This program does that.

How the irrational normalisations are removed.  The su(5) generators g_a of the paper are orthonormal;
the 4 diagonal ones carry the factors v_k = 1/sqrt(2k(k+1)).  Write g_a = s_a g'_a with s_a = 1 for the
20 off-diagonal generators and s_a = v_k for the diagonal ones, so that the g'_a have entries in Q(i).
The structure constants are trilinear and R10(g) is linear in g, so every tensor T of this construction has
the form  T_ijk = s_i s_j s_k T'_ijk  with T' rational (s = 1 on the 30 indices of the copies).  Then
    Tri(T)_ijk = s_i s_j s_k * sum_pqr w_p w_q w_r T'_ipq T'_qjr T'_rpk ,   w_p = s_p^2  (rational),
    <A, B>     = sum_ijk w_i w_j w_k A'_ijk B'_ijk .
All computations below are done on the primed components with the weights w; integers are used throughout
(w = W/120 with integer W), and the common factors are tracked as fractions.

What is computed.
  1. The 10 basis tensors B_f, B_cc (3), B_cd^0 (3), B_cd^1 (3) of experiment 10, as integer arrays.
  2. Their invariance under all 24 generators of su(5) (exactly 0), and the rank of their Gram matrix (10).
  3. U0 = -3 B_f(int) + 5 sum_c B_cc(int), proportional to U* of the paper (x = -3/5, y = 1); Tri(U0) = lambda0 U0 exactly.
  4. The derivative DTri(U0) on the 10 basis tensors: each image lies in the span exactly (residual 0), which
     gives the 10 x 10 rational matrix J of DTri(U0)/lambda0 on the invariant subspace.
  5. Characteristic polynomial of J, ranks of J - mu, and the action on the 8 directions and the in-plane direction.
     The eigenvalue 3 belongs to U0 itself (Tri is cubic); the other 9 are the tangent multipliers of F.
  6. The damping window of convention A, |1 - kappa + kappa mu| < 1, for mu = -21/8 and mu = 33/16.
Side checks in floating point: the integer tensors, multiplied by s, agree with the tensors of experiments 6 and 10.

Output: results/<this file name>.txt
"""
import os
import sys
from fractions import Fraction

import numpy as np
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "results", os.path.splitext(os.path.basename(__file__))[0] + ".txt")
_lines = []


def log(s=""):
    print(s, flush=True)
    _lines.append(str(s))


# ---------------------------------------------------------------------------------------------------------
# generators: G2[a] = 2 g'_a, Gaussian-integer 5 x 5 matrices, in the order of hexagon_exp6 (su5_generators)
# ---------------------------------------------------------------------------------------------------------
def generators_times_2():
    gens, w = [], []
    for i in range(5):
        for j in range(i + 1, 5):
            A = np.zeros((5, 5), dtype=complex); A[i, j], A[j, i] = 1, -1
            gens.append(A); w.append(Fraction(1))
            Bm = np.zeros((5, 5), dtype=complex); Bm[i, j], Bm[j, i] = 1j, 1j
            gens.append(Bm); w.append(Fraction(1))
    for k in range(1, 5):
        D = np.zeros((5, 5), dtype=complex)
        for t in range(k):
            D[t, t] = 2j
        D[k, k] = -2j * k
        gens.append(D); w.append(Fraction(1, 2 * k * (k + 1)))      # w = v_k^2
    return gens, w


def real10_int(M):
    R = np.zeros((10, 10), dtype=np.int64)
    re, im = np.rint(M.real).astype(np.int64), np.rint(M.imag).astype(np.int64)
    assert np.all(re == M.real) and np.all(im == M.imag)
    R[:5, :5], R[:5, 5:], R[5:, :5], R[5:, 5:] = re, -im, im, re
    return R


G2, W_GEN = generators_times_2()
R2 = [real10_int(g) for g in G2]                       # = 2 R10(g'_a)
J10 = real10_int(1j * np.eye(5))
F4 = np.zeros((24, 24, 24), dtype=np.int64)            # = 4 f'_abc = -Re tr([G2a, G2b] G2c)
for a in range(24):
    for b in range(24):
        C = G2[a] @ G2[b] - G2[b] @ G2[a]
        for c in range(24):
            v = -np.trace(C @ G2[c]).real
            assert v == round(v)
            F4[a, b, c] = int(round(v))

w54 = W_GEN + [Fraction(1)] * 30                       # weights w_i = s_i^2
WI = np.array([int(x * 120) for x in w54], dtype=np.int64)   # integer weights, w = WI / 120
assert all(Fraction(int(WI[i]), 120) == w54[i] for i in range(54))
S_FLOAT = np.sqrt(np.array([float(x) for x in w54]))


def blk(c):
    return slice(24 + 10 * c, 34 + 10 * c)


def antisym6(T):
    return (T - T.transpose(1, 0, 2) + T.transpose(1, 2, 0) - T.transpose(2, 1, 0) + T.transpose(2, 0, 1)
            - T.transpose(0, 2, 1))


def base_f_int():
    T = np.zeros((54, 54, 54), dtype=np.int64)
    T[:24, :24, :24] = F4
    assert np.array_equal(antisym6(T), 6 * T)          # F4 is totally antisymmetric
    return T                                           # = 4 B_f (primed components)


def base_cd_int(c, d, use_j):
    T = np.zeros((54, 54, 54), dtype=np.int64)
    for a in range(24):
        T[a, blk(c), blk(d)] = -(J10 @ R2[a] if use_j else R2[a])
    return antisym6(T)                                 # = 12 B_cd (primed components)


# ---------------------------------------------------------------------------------------------------------
# weighted contraction in int64 with a bound against overflow
# ---------------------------------------------------------------------------------------------------------
def sandwich_w(A, B, C):
    """sum_pqr W_p W_q W_r A_ipq B_qjr C_rpk  (= 120^3 times the contraction with the weights w)."""
    At = A * WI[None, :, None] * WI[None, None, :]
    Bt = B * WI[None, None, :]
    bound = np.tensordot(np.tensordot(np.abs(At).astype(float), np.abs(Bt).astype(float), axes=([2], [0])),
                         np.abs(C).astype(float), axes=([1, 3], [1, 0])).max()
    assert bound < 2.0 ** 62, "int64 overflow bound"
    X = np.tensordot(At, Bt, axes=([2], [0]))          # (i, p, j, r)
    return np.tensordot(X, C, axes=([1, 3], [1, 0]))   # (i, j, k)


def tri_w(T):
    return sandwich_w(T, T, T)


def dtri_w(U, V):
    return sandwich_w(V, U, U) + sandwich_w(U, V, U) + sandwich_w(U, U, V)


def obj(T):
    return T.astype(object)


W3 = (WI[:, None, None] * WI[None, :, None] * WI[None, None, :]).astype(object)   # 120^3 w_i w_j w_k


def inner_w(A, B):
    """120^3 <A, B> as a Python integer."""
    return int((obj(A) * obj(B) * W3).sum())


def main():
    log("Experiment 11: tangent operator of the 54-dimensional crystal on the su(5)-invariant subspace, exact rational arithmetic")
    log("python %s, numpy %s, sympy %s" % (sys.version.split()[0], np.__version__, sp.__version__))
    Bf = base_f_int()
    Bcc = [base_cd_int(c, c, False) for c in range(3)]
    pairs = [(0, 1), (0, 2), (1, 2)]
    B0 = [base_cd_int(c, d, False) for c, d in pairs]
    B1 = [base_cd_int(c, d, True) for c, d in pairs]
    basis = [Bf] + Bcc + B0 + B1
    names = ["B_f", "B_11", "B_22", "B_33", "B0_12", "B0_13", "B0_23", "B1_12", "B1_13", "B1_23"]
    log("1. basis: 10 integer tensors; max |entry| = %d; nonzero entries: %s"
        % (max(int(np.abs(T).max()) for T in basis), [int(np.count_nonzero(T)) for T in basis]))

    # --- side check in floating point: the same tensors as in experiments 6 and 10 -------------------
    sys.path.insert(0, HERE)
    import hexagon_exp6_54d_kappa_v0 as m6
    import hexagon_exp10_54d_symmetry_restricted_v0 as e10
    s3 = S_FLOAT[:, None, None] * S_FLOAT[None, :, None] * S_FLOAT[None, None, :]
    ref = [e10.base_f()] + [e10.base_cd(c, c, False) for c in range(3)] + [e10.base_cd(c, d, False) for c, d in pairs] \
          + [e10.base_cd(c, d, True) for c, d in pairs]
    scale = [4.0] + [12.0] * 9
    dev = max(float(np.abs(T * s3 / sc - R).max()) for T, sc, R in zip(basis, scale, ref))
    log("   side check (floating point): integer tensors times s_i s_j s_k, divided by 4 (B_f) or 12 (others), "
        "against the tensors of experiment 10: max difference %.1e" % dev)

    # --- 2. su(5) invariance, exactly ------------------------------------------------------------------
    worst = 0
    for a in range(24):
        # generator a on an index, primed components: (X T)'_b.. = sum_c X'_bc w_c T'_c.. ; common factors dropped
        X = np.zeros((54, 54), dtype=np.int64)
        X[:24, :24] = -F4[a] * WI[None, :24]            # adjoint block: -4 f'_abc * 120 w_c
        for c in range(3):
            X[blk(c), blk(c)] = 2 * 120 * R2[a]         # copies: 4 * 120 * R10(g'_a), w = 1
        for T in basis:
            Y = (np.einsum("ia,ajk->ijk", X, T) + np.einsum("ja,iak->ijk", X, T) + np.einsum("ka,ija->ijk", X, T))
            worst = max(worst, int(np.abs(Y).max()))
    log("2. su(5) invariance of the 10 basis tensors under all 24 generators: max |X_a . T| = %d (exact integers)" % worst)
    G = sp.Matrix(10, 10, lambda i, j: sp.Rational(inner_w(basis[i], basis[j]), 120 ** 3))
    log("   Gram matrix of the basis (weighted inner product): rank %d; diagonal %s" % (G.rank(), [str(G[i, i]) for i in range(10)]))
    offdiag = [(names[i], names[j], str(G[i, j])) for i in range(10) for j in range(i + 1, 10) if G[i, j] != 0]
    log("   nonzero off-diagonal entries of the Gram matrix: %s" % (offdiag if offdiag else "none"))
    Ginv = G.inv()

    def coords(Xint, factor):
        """exact coordinates of the tensor factor * Xint in the basis; the residual is checked to be exactly 0."""
        rhs = sp.Matrix([sp.Rational(inner_w(Xint, Bi), 120 ** 3) for Bi in basis]) * factor
        c = Ginv * rhs
        den = sp.ilcm(*[sp.fraction(sp.nsimplify(x))[1] for x in c] + [sp.fraction(sp.nsimplify(factor))[1]])
        lhs = obj(Xint) * int(factor * den)
        rhs_t = sum(int(c[i] * den) * obj(basis[i]) for i in range(10))
        resid = int(np.abs(lhs - rhs_t).max())
        return c, resid

    # --- 3. the crystal ----------------------------------------------------------------------------------
    U0 = -3 * Bf + 5 * (Bcc[0] + Bcc[1] + Bcc[2])
    Uref = m6.build_54()
    Ufl = U0 * s3
    Ufl = Ufl / np.linalg.norm(Ufl)
    log("3. U0 = -3 B_f(int) + 5 sum_c B_cc(int)  (x = -3/5, y = 1 of experiment 6)")
    log("   side check (floating point): U0 normalised against build_54() of experiment 6: max difference %.1e"
        % float(min(np.abs(Ufl - Uref).max(), np.abs(Ufl + Uref).max())))
    TU = tri_w(U0)                                      # = 120^3 Tri'(U0)
    cU, rU = coords(TU, sp.Rational(1, 120 ** 3))
    u0 = sp.Matrix([-3, 5, 5, 5, 0, 0, 0, 0, 0, 0])
    lam0 = cU[0] / u0[0]
    log("   Tri(U0) in the basis: %s ; residual outside the span: %d" % ([str(x) for x in cU], rU))
    log("   Tri(U0) = lambda0 U0 exactly: %s ; lambda0 = %s" % (cU == lam0 * u0, lam0))

    # --- 4. the derivative on the 10 basis tensors ------------------------------------------------------
    J = sp.zeros(10, 10)
    worst = 0
    for i, Bi in enumerate(basis):
        c, r = coords(dtri_w(U0, Bi), sp.Rational(1, 120 ** 3))
        worst = max(worst, r)
        J[:, i] = c / lam0
    log("4. DTri(U0) B_i lies in the span of the 10 basis tensors for every i: max residual %d (exact integers)" % worst)
    log("   J = DTri(U0)/lambda0 on the invariant subspace (columns = images of the basis tensors):")
    for i in range(10):
        log("     " + "  ".join("%8s" % str(J[i, j]) for j in range(10)))

    # --- 5. spectrum -------------------------------------------------------------------------------------
    x = sp.symbols("x")
    cp = sp.factor(J.charpoly(x).as_expr())
    log("5. characteristic polynomial of J: %s" % cp)
    expected = (x - 3) * (x + sp.Rational(21, 8)) * (x - sp.Rational(33, 16)) ** 8
    log("   equals (x - 3)(x + 21/8)(x - 33/16)^8: %s" % (sp.expand(J.charpoly(x).as_expr() - expected) == 0))
    I10 = sp.eye(10)
    log("   J u0 = 3 u0 (the crystal itself; Tri is cubic): %s" % (J * u0 == 3 * u0))
    log("   rank of J - 33/16: %d  (eigenspace of 33/16 has dimension %d)" % ((J - sp.Rational(33, 16) * I10).rank(), 10 - (J - sp.Rational(33, 16) * I10).rank()))
    log("   rank of J + 21/8: %d  (eigenspace of -21/8 has dimension %d)" % ((J + sp.Rational(21, 8) * I10).rank(), 10 - (J + sp.Rational(21, 8) * I10).rank()))
    log("   (J - 3)(J + 21/8)(J - 33/16) = 0 (J is diagonalisable): %s"
        % ((J - 3 * I10) * (J + sp.Rational(21, 8) * I10) * (J - sp.Rational(33, 16) * I10) == sp.zeros(10, 10)))
    eight = {"B_11 - B_22": [0, 1, -1, 0, 0, 0, 0, 0, 0, 0], "B_22 - B_33": [0, 0, 1, -1, 0, 0, 0, 0, 0, 0]}
    for k in range(4, 10):
        v = [0] * 10; v[k] = 1; eight[names[k]] = v
    g_u = (u0.T * G * u0)[0]
    ok8, orth8 = True, True
    for nm, v in eight.items():
        v = sp.Matrix(v)
        ok8 = ok8 and (J * v == sp.Rational(33, 16) * v)
        orth8 = orth8 and ((u0.T * G * v)[0] == 0)
    log("   the 8 directions (B_11 - B_22, B_22 - B_33, B0_cd, B1_cd): J v = (33/16) v exactly for all 8: %s ; "
        "all 8 orthogonal to U0: %s" % (ok8, orth8))
    # in-plane direction: the vector of span(B_f, sum B_cc) orthogonal to U0
    p = sp.Matrix([0, 1, 1, 1, 0, 0, 0, 0, 0, 0])
    vp = p - ((u0.T * G * p)[0] / g_u) * u0
    Jv = J * vp
    Jv_perp = Jv - ((u0.T * G * Jv)[0] / g_u) * u0
    log("   in-plane direction v (in span(B_f, sum B_cc), orthogonal to U0): P_perp J v = (-21/8) v exactly: %s"
        % (Jv_perp == -sp.Rational(21, 8) * vp))
    w_m = (J + sp.Rational(21, 8) * I10).nullspace()[0]
    log("   eigenvector of J for -21/8, in the basis: %s ; it lies in span(B_f, sum B_cc): %s"
        % ([str(t) for t in (w_m / w_m[1])], (w_m[1] == w_m[2] == w_m[3]) and all(w_m[k] == 0 for k in range(4, 10))))

    # --- 6. damping window --------------------------------------------------------------------------------
    k = sp.symbols("kappa", positive=True)
    for mu in (sp.Rational(-21, 8), sp.Rational(33, 16)):
        expr = 1 - k + k * mu
        sol = sp.reduce_inequalities([expr < 1, expr > -1], k)
        log("6. convention A, |1 - kappa + kappa mu| < 1 with mu = %s: 1 - kappa + kappa mu = %s ; holds for: %s"
            % (mu, sp.expand(expr), sol))
    log()
    log("summary: on the 10-dimensional su(5)-invariant subspace, the tangent multipliers of F at U* are exactly")
    log("  33/16 with multiplicity 8 (the directions B_11 - B_22, B_22 - B_33, B0_cd, B1_cd) and -21/8 with multiplicity 1")
    log("  (the in-plane direction).  The numbers that experiments 10 and 10b gave in double precision are exact.")
    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    with open(OUT, "w", encoding="utf-8") as fh:
        fh.write("\n".join(_lines) + "\n")
        fh.write("\ncommand: python3 %s\n" % os.path.basename(__file__))


if __name__ == "__main__":
    sys.exit(main())
