#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Hexagon paper, Experiment 0: checks of the structural statements (no random numbers).

(a) Clifford-degree spectrum (exact integers). For the quaternion (n = 4) and octonion (n = 8) tables, with slices
    M_j = T[:, j, :], every product X = M_{a1}...M_{ak} of k distinct imaginary slices (a1 < ... < ak) satisfies
    Phi(X) := sum_p M_p X M_p = lambda_k X with lambda_k = 1 - (-1)^k (n - 1 - 2k); the products of degree
    k <= (n-1)/2 are linearly independent and span End(R^n) for n = 8 (rank computed exactly).
(b) Two-block anti-Jacobi family (float64, residuals reported). For h = su(N) with V = k copies of N + Nbar
    (realified), the tensor T(x, y) = x f + y T_hVV satisfies Tri(T) = P0 f + P1 T_hVV with
    P0 = -(h/2) x^3 - (I_V/2) y^3,  P1 = -(h/2) x y^2 + (h/2 - C2(V)) y^3,
    where h = sum_bc f_abc^2, I_V = -Tr_V(T_a T_a), C2(V) = -(sum_a T_a^2)_pp are measured from the matrices.
    Checked at several (x, y) for (N, k) = (2,1), (2,2), (3,1), (3,2), (4,1), (5,3).
(c) Flat-Gram condition: at r = x/y = -k/N the one-leg Gram matrix is proportional to I iff N^2 - N k - k^2 = 1;
    at those points Tri(T) = lambda T with lambda = (N - k) / (2 k^2 (k + 3N)) after normalisation.
(d) The (N, k) = (2, 1) flat tensor is a G2 3-form: the cross product a x b := T(a, b, .) on R^7 satisfies
    |a x b|^2 = c (|a|^2 |b|^2 - <a,b>^2) for a fixed c (checked on deterministic vectors).
(e) Integer solutions of N^2 - N k - k^2 = 1 with 1 <= k < N <= 1000 (exhaustive, exact integers).
(f) Gradient identity: grad I_K4(T) = 4 Tri(T) for T in Lambda^3 and in Sym^3 (N = 6, deterministic tensors),
    with I_K4(T) = sum T_ijk T_ipq T_qjr T_rpk; the four vertex derivatives are computed separately.
    Also S(T) = -Tri(T) on Lambda^3, with S(T)_ijk = sum T_ipq T_rjq T_rpk.
"""
import itertools
import sys

import numpy as np
import sympy as sp

from hexagon_exp1_composition_tables_exact_v0 import table

OUT = "results/hexagon_exp0_structure_checks_v0.txt"
_lines = []


def log(s=""):
    print(s, flush=True)
    _lines.append(str(s))


# ---------------------------------------------------------------- (a)
def imat_mul(A, B):
    n = len(A)
    return [[sum(A[i][t] * B[t][j] for t in range(n)) for j in range(n)] for i in range(n)]


def clifford_spectrum(n):
    T = table(n)
    M = [[[T[i][j][k] for k in range(n)] for i in range(n)] for j in range(n)]
    I = [[int(i == j) for j in range(n)] for i in range(n)]
    rows = []
    deg = {}
    ok = True
    for k in range(0, n):
        for S in itertools.combinations(range(1, n), k):
            X = I
            for a in S:
                X = imat_mul(X, M[a])
            P = [[0] * n for _ in range(n)]
            for p in range(n):
                Y = imat_mul(imat_mul(M[p], X), M[p])
                P = [[P[i][j] + Y[i][j] for j in range(n)] for i in range(n)]
            lam = 1 - (-1) ** k * (n - 1 - 2 * k)
            if P != [[lam * X[i][j] for j in range(n)] for i in range(n)]:
                ok = False
            if 2 * k <= n - 1:
                deg.setdefault(k, []).append(sum(X, []))
                rows.append(sum(X, []))
    rank = sp.Matrix(rows).rank() if n == 8 else None
    log(f"[n = {n}] Phi(X) = lambda_k X for every product of k distinct imaginary slices (k = 0..{n - 1}): {ok}")
    for k, xs in deg.items():
        log(f"   degree k = {k}: {len(xs)} products, lambda_k = {1 - (-1) ** k * (n - 1 - 2 * k)}")
    if rank is not None:
        log(f"   rank of the products of degree k <= {(n - 1) // 2}: {rank} (= n^2 = {n * n}: {rank == n * n})")


# ---------------------------------------------------------------- (b), (c), (d)
def su_gens(N):
    gens = []
    for i in range(N):
        for j in range(i + 1, N):
            A = np.zeros((N, N), complex)
            A[i, j], A[j, i] = 0.5, -0.5
            gens.append(A)
            B = np.zeros((N, N), complex)
            B[i, j], B[j, i] = 0.5j, 0.5j
            gens.append(B)
    for m in range(1, N):
        D = np.zeros((N, N), complex)
        v = 1.0 / np.sqrt(2.0 * m * (m + 1))
        D[:m, :m] = np.diag([1j * v] * m)
        D[m, m] = -1j * m * v
        gens.append(D)
    return gens


def realify(M):
    n = M.shape[0]
    R = np.zeros((2 * n, 2 * n))
    R[:n, :n], R[:n, n:], R[n:, :n], R[n:, n:] = M.real, -M.imag, M.imag, M.real
    return R


def two_block(N, k):
    g = su_gens(N)
    dh = len(g)
    f = np.zeros((dh, dh, dh))
    for a in range(dh):
        for b in range(dh):
            C = g[a] @ g[b] - g[b] @ g[a]
            for c in range(dh):
                f[a, b, c] = -2.0 * np.real(np.trace(C @ g[c]))
    R = [realify(x) for x in g]
    # representation of k copies on V (dimension 2Nk), block diagonal
    dv = 2 * N * k
    TV = [np.kron(np.eye(k), r) for r in R]
    # sign convention: [T_a, T_b] = sum_c f_abc T_c
    errc = max(np.abs(TV[a] @ TV[b] - TV[b] @ TV[a] - sum(f[a, b, c] * TV[c] for c in range(dh))).max()
               for a in range(dh) for b in range(dh))
    d = dh + dv
    F = np.zeros((d, d, d))
    F[:dh, :dh, :dh] = f
    H = np.zeros((d, d, d))
    for a in range(dh):
        M = -TV[a]
        H[a, dh:, dh:] = M          # (a, p, q)
        H[dh:, dh:, a] = M          # (p, q, a)
        H[dh:, a, dh:] = -M         # (p, a, q)
    h = float(np.einsum("abc,abc", f, f) / dh)
    IV = float(-np.trace(TV[0] @ TV[0]))
    C2 = float(-(sum(t @ t for t in TV))[0, 0])
    return dict(F=F, H=H, h=h, IV=IV, C2=C2, dh=dh, dv=dv, errc=errc)


def tri(T):
    return np.einsum("ipq,qjr,rpk->ijk", T, T, T, optimize=True)


def check_two_block(N, k):
    B = two_block(N, k)
    F, H, h, IV, C2 = B["F"], B["H"], B["h"], B["IV"], B["C2"]
    log(f"[su({N}) + {k}({N}+{N}bar)] d_h = {B['dh']}, d_v = {B['dv']}; measured h = {h:.12f}, I_V = {IV:.12f},"
        f" C2(V) = {C2:.12f}; commutator check {B['errc']:.1e}; d_h I_V - d_v C2 = {B['dh'] * IV - B['dv'] * C2:.1e}")
    worst = 0.0
    for x, y in ((0.37, -1.21), (-0.6, 1.0), (1.3, 0.45), (-2.0, 0.7)):
        T = x * F + y * H
        P0 = -(h / 2) * x ** 3 - (IV / 2) * y ** 3
        P1 = -(h / 2) * x * y ** 2 + (h / 2 - C2) * y ** 3
        worst = max(worst, float(np.abs(tri(T) - (P0 * F + P1 * H)).max()))
    log(f"   max |Tri(T(x,y)) - (P0 f + P1 T_hVV)| over 4 points (x,y): {worst:.1e}")
    r = -k / N
    T = r * F + H
    G = np.einsum("acd,bcd->ab", T, T)
    flat = float(np.abs(G - G[0, 0] * np.eye(len(G))).max() / G[0, 0])
    U = T / np.linalg.norm(T)
    P = tri(U)
    lam = float(np.vdot(P, U))
    res = float(np.linalg.norm(P - lam * U))
    norm1 = N * N - N * k - k * k
    pred = (N - k) / (2 * k * k * (k + 3 * N))
    log(f"   at r = -k/N = {r:+.6f}: N^2 - N k - k^2 = {norm1}; Gram flatness (max rel. deviation from c I) = {flat:.1e};"
        f" Tri(U) = lambda U residual {res:.1e}, lambda = {lam:.12f}"
        + (f" (formula (N-k)/(2k^2(k+3N)) = {pred:.12f})" if norm1 == 1 else ""))
    return U


def g2_check(U):
    T = U * np.sqrt(42) / np.linalg.norm(U)   # scale so that the cross-product constant is 1 if it is a G2 form
    d = T.shape[0]
    vals = []
    for s in range(6):
        a = np.sin(np.arange(d) * (0.7 + s) + 0.3)
        b = np.cos(np.arange(d) * (1.1 + 0.5 * s) + 0.2)
        ab = np.einsum("i,j,ijk->k", a, b, T)
        vals.append(float(ab @ ab / (a @ a * (b @ b) - (a @ b) ** 2)))
    log(f"   G2 test |a x b|^2 / (|a|^2|b|^2 - <a,b>^2) on 6 deterministic pairs: {[round(v, 12) for v in vals]}")
    # 3-form identity: sum_k T_ijk T_lmk = c(d_il d_jm - d_im d_jl) + psi_ijlm, psi totally antisymmetric
    S = np.einsum("ijk,lmk->ijlm", T, T)
    c = vals[0]
    I = np.eye(d)
    psi = S - c * (np.einsum("il,jm->ijlm", I, I) - np.einsum("im,jl->ijlm", I, I))
    asym = max(float(np.abs(psi + psi.transpose(0, 2, 1, 3)).max()), float(np.abs(psi + psi.transpose(0, 1, 3, 2)).max()))
    log(f"   remainder psi of sum_k T_ijk T_lmk - c(d_il d_jm - d_im d_jl) is totally antisymmetric to {asym:.1e}"
        f" (|psi|^2 = {float((psi * psi).sum()):.6f}; for the G2 4-form *phi with this scaling: 168)")


def gradient_check():
    N = 6
    W = np.sin(np.arange(N ** 3) * 0.7 + 0.3).reshape(N, N, N)
    perms = list(itertools.permutations(range(3)))
    sgn = [round(np.linalg.det(np.eye(3)[list(p)])) for p in perms]
    A = sum(sg * W.transpose(p) for p, sg in zip(perms, sgn)) / 6
    Sy = sum(W.transpose(p) for p in perms) / 6
    for name, T in (("Lambda^3", A), ("Sym^3", Sy), ("generic", W)):
        t1 = np.einsum("apq,qbr,rpc->abc", T, T, T)
        t2 = np.einsum("ajk,cjr,rbk->abc", T, T, T)
        t3 = np.einsum("ibk,ipa,cpk->abc", T, T, T)
        t4 = np.einsum("ijc,ibq,qja->abc", T, T, T)
        g = t1 + t2 + t3 + t4
        # check that the four terms really are the gradient: directional derivative of the quartic
        V = np.cos(np.arange(N ** 3) * 1.3 + 0.1).reshape(N, N, N)
        I = lambda X: float(np.einsum("ijk,ipq,qjr,rpk->", X, X, X, X))
        h = 1e-4
        fd = (I(T + h * V) - I(T - h * V)) / (2 * h) - (I(T + 2 * h * V) - 2 * I(T + h * V) + 2 * I(T - h * V) - I(T - 2 * h * V)) / (12 * h)
        log(f"   {name:8s}: |grad I - 4 Tri| / |Tri| = {np.linalg.norm(g - 4 * t1) / np.linalg.norm(t1):.1e};"
            f"  check of the gradient formula, |<grad I, V> - dI/dV| / |dI/dV| = {abs(float(np.vdot(g, V)) - fd) / abs(fd):.1e}")
    TA = tri(A)
    asym = max(float(np.abs(TA + TA.transpose(p)).max()) for p in ((1, 0, 2), (0, 2, 1), (2, 1, 0)))
    log(f"   Tri(Lambda^3) in Lambda^3: max |Tri(T) + (Tri(T) with two legs swapped)| = {asym:.1e}")
    S = np.einsum("ipq,rjq,rpk->ijk", A, A, A)
    log(f"   S(T) + Tri(T) on Lambda^3: max |.| = {np.abs(S + tri(A)).max():.1e}")


def main():
    log("Experiment 0: structural checks for the Hexagon paper (no random numbers)")
    log("")
    log("(a) Clifford-degree spectrum of Phi(X) = sum_p M_p X M_p (exact integers)")
    for n in (4, 8):
        clifford_spectrum(n)
    log("")
    log("(b)-(c) two-block anti-Jacobi family T(x,y) = x f_su(N) + y T_hVV")
    U21 = None
    for N, k in ((2, 1), (2, 2), (3, 1), (3, 2), (4, 1), (5, 3)):
        U = check_two_block(N, k)
        if (N, k) == (2, 1):
            U21 = U
    log("")
    log("(d) the (N, k) = (2, 1) flat tensor as a 3-form on R^7")
    g2_check(U21)
    log("")
    log("(e) integer solutions of N^2 - N k - k^2 = 1, 1 <= k < N <= 1000 (exhaustive)")
    sols = [(N, k) for N in range(2, 1001) for k in range(1, N) if N * N - N * k - k * k == 1]
    fib = [1, 1]
    while fib[-1] < 3000:
        fib.append(fib[-1] + fib[-2])
    F = {i + 1: v for i, v in enumerate(fib)}   # F_1 = F_2 = 1
    pairs = [(F[2 * m + 1], F[2 * m]) for m in range(1, 9) if F[2 * m + 1] <= 1000]
    log(f"   solutions: {sols}")
    log(f"   (F_(2m+1), F_2m) with F_1 = F_2 = 1: {pairs};  equal: {sols == pairs}")
    log(f"   total dimensions d = k(k + 3N): {[k * (k + 3 * N) for N, k in sols]}")
    log("")
    log("(f) gradient identity grad I_K4 = 4 Tri (N = 6, deterministic tensors)")
    gradient_check()
    with open(OUT, "w", encoding="utf-8") as fh:
        fh.write("\n".join(_lines) + "\n")


if __name__ == "__main__":
    sys.exit(main())
