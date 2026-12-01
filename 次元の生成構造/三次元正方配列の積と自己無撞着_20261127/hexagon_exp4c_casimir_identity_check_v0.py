#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Hexagon paper, Experiment 4c: numerical check of a candidate identity (**) toward a general proof of the
multiplier formula of Proposition 7.3 (no random numbers; double precision).

Setting: compact simple Lie algebra with orthonormal basis, adjoint matrices T_a = -f_a (so (T_a)_bc = -f_abc),
Omega(A) = sum_p T_p A T_p, K_j(A) = sum_p [T_p, T_j] A T_p, J_j(A) = sum_p T(A e_p) T_j T_p with T(x) = sum_a x_a T_a.
Candidate identity (**), for every j:
    Omega(A) T_j + T_j Omega(A) + 4 K_j(A) + 2 J_j(A) = T(Omega(A) e_j).
It was found by hand while trying to complete the proof of Proposition 7.3 and was first checked with seeded
random matrices (ad-hoc item X3 of Appendix D). Here: deterministic symmetric A = S + S^T with S_ab = sin(1.3 a + 0.7 b + 0.1 t),
t = 0, 1, 2, and a deterministic non-symmetric B_ab = cos(0.9 a + 1.1 b) for contrast.
Algebras: su(2), su(3), su(4), so(5), so(7), so(8), sp(2), sp(3) (bases built numerically and orthonormalised).
Status: a numerical observation only; a proof of (**) and the step from (**) to Proposition 7.3 are not given.
"""
import itertools
import sys

import numpy as np

OUT = "results/hexagon_exp4c_casimir_identity_check_v0.txt"
_lines = []


def log(s=""):
    print(s, flush=True)
    _lines.append(str(s))


def from_basis(B):
    d = len(B)
    G = np.array([[np.trace(a.T @ b) for b in B] for a in B])
    w, U = np.linalg.eigh(G)
    B = [sum(U[k, m] * B[k] for k in range(d)) / np.sqrt(w[m]) for m in range(d)]
    f = np.zeros((d, d, d))
    for a in range(d):
        for b in range(d):
            C = B[a] @ B[b] - B[b] @ B[a]
            for c in range(d):
                f[a, b, c] = np.trace(B[c].T @ C)
    return f


def real(M):
    return np.block([[M.real, -M.imag], [M.imag, M.real]])


def so(n):
    B = []
    for i, j in itertools.combinations(range(n), 2):
        E = np.zeros((n, n))
        E[i, j], E[j, i] = 1, -1
        B.append(E)
    return from_basis(B)


def su(n):
    B = []
    for i, j in itertools.combinations(range(n), 2):
        E = np.zeros((n, n), complex)
        E[i, j], E[j, i] = 1, -1
        B.append(real(E))
        E = np.zeros((n, n), complex)
        E[i, j], E[j, i] = 1j, 1j
        B.append(real(E))
    for k in range(1, n):
        E = np.zeros((n, n), complex)
        for i in range(k):
            E[i, i] = 1j
        E[k, k] = -1j * k
        B.append(real(E))
    return from_basis(B)


def sp(n):
    m = 2 * n
    J = np.block([[np.zeros((n, n)), np.eye(n)], [-np.eye(n), np.zeros((n, n))]])
    cand = []
    for i, j in itertools.product(range(m), repeat=2):
        for z in (1, 1j):
            E = np.zeros((m, m), complex)
            E[i, j] = z
            cand.append(E)
    vecs = [np.concatenate([(E + E.conj().T).ravel(), (E.T @ J + J @ E).ravel()]) for E in cand]
    M = np.array(vecs).T
    M = np.vstack([M.real, M.imag])
    _, s, vt = np.linalg.svd(M)
    null = vt[(s > 1e-9).sum():]
    return from_basis([real(sum(c * E for c, E in zip(v, cand))) for v in null])


def check(f, name):
    d = f.shape[0]
    h = float(np.einsum("abc,abc", f, f) / d)
    T = -f
    Tx = lambda x: np.einsum("a,abc->bc", x, T)
    Om = lambda A: sum(T[p] @ A @ T[p] for p in range(d))

    def err(A):
        OA = Om(A)
        worst = 0.0
        for j in range(d):
            K = sum((T[p] @ T[j] - T[j] @ T[p]) @ A @ T[p] for p in range(d))
            Jp = sum(Tx(A[:, p]) @ T[j] @ T[p] for p in range(d))
            lhs = OA @ T[j] + T[j] @ OA + 4 * K + 2 * Jp
            rhs = Tx(OA[:, j])
            worst = max(worst, float(np.max(np.abs(lhs - rhs)) / max(np.max(np.abs(rhs)), 1e-300)))
        return worst
    a, b = np.meshgrid(np.arange(d), np.arange(d), indexing="ij")
    ws = max(err(np.sin(1.3 * a + 0.7 * b + 0.1 * t) + np.sin(1.3 * a + 0.7 * b + 0.1 * t).T) for t in range(3))
    wn = err(np.cos(0.9 * a + 1.1 * b))
    log(f"   {name:6s} dim {d:3d}, h = {h:.3f}: (**) relative error, symmetric A (3 matrices) {ws:.2e};"
        f" non-symmetric B {wn:.2e}")


def main():
    log("Experiment 4c: candidate identity (**) (numerical observation, no random numbers)")
    for name, f in (("su(2)", su(2)), ("su(3)", su(3)), ("su(4)", su(4)), ("so(5)", so(5)), ("so(7)", so(7)),
                    ("so(8)", so(8)), ("sp(2)", sp(2)), ("sp(3)", sp(3))):
        check(f, name)
    with open(OUT, "w", encoding="utf-8") as fh:
        fh.write("\n".join(_lines) + "\n")


if __name__ == "__main__":
    sys.exit(main())
