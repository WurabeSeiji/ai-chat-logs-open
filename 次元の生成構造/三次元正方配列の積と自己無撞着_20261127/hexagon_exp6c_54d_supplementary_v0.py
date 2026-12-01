#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Hexagon paper, Experiment 6c: supplementary computations for the 54-dim crystal and for phi (no random numbers).
These were first done as ad-hoc commands (Appendix D, items X15-X18) and are redone here as a program.

(a) phi on R^7 (the imaginary part of the octonion table, entries with distinct indices): the full spectrum of the
    tangent operator L(v) = P DTri_phi(v) / lambda on Lambda^3(R^7) (dense 343 x 343 matrix), lambda = 1/14.
(b) U* (54-dim crystal): the eight largest tangent multipliers (ARPACK) and, for each eigenvector, the fraction of
    its squared norm in the sectors hhh, (h, V_c, V_c) with the same copy c, (h, V_c, V_d) with different copies,
    and the overlap of the eigenvectors with the 3-dim subspace spanned by the copy-weight directions.
(c) kappa = 0.3: the trajectories from copy1(+1e-3) and copy1(-1e-3) at n = 100, 500, 3000.
(d) kappa = 0.3: copy1(-1e-3) combined with copy2(+1e-6) (breaks the V2 <-> V3 symmetry), 3000 and 6000 steps;
    and a second generic direction W'_n = sin(1.7 n + 0.4) (projected to Lambda^3, orthogonal to U*, normalised),
    delta = 1e-6, 1e-3, 1e-1, 6000 steps.
"""
import collections
import sys

import numpy as np
from scipy.sparse.linalg import LinearOperator, eigsh

import hexagon_exp6_54d_kappa_v0 as m
from hexagon_exp1_composition_tables_exact_v0 import table

OUT = "results/hexagon_exp6c_54d_supplementary_v0.txt"
_lines = []


def log(s=""):
    print(s, flush=True)
    _lines.append(str(s))


U0 = m.build_54()
H = np.zeros(54, bool)
H[:24] = True
CP = [np.zeros(54, bool) for _ in range(3)]
for c in range(3):
    CP[c][24 + 10 * c:34 + 10 * c] = True


def mask(a, b, c):
    return a[:, None, None] & b[None, :, None] & c[None, None, :]


HHH = mask(H, H, H)
SAME = [mask(H, c, c) | mask(c, H, c) | mask(c, c, H) for c in CP]


def gram(U):
    w = np.linalg.eigvalsh(np.einsum("acd,bcd->ab", U, U))
    nz = w[w > 1e-10 * w.max()]
    return len(nz), float(nz.min() / nz.max())


def report(U):
    tot = float(np.sum(U * U))
    wc = [round(float(np.sum(U[s] ** 2)) / tot, 4) for s in SAME]
    rk, ratio = gram(U)
    return (f"su(5) block {float(np.sum(U[HHH] ** 2)) / tot:.4f}, copy blocks {wc}, lambda {float(np.vdot(m.tri(U), U)):+.6f},"
            f" Gram rank {rk} (min/max eigenvalue {ratio:.6f})")


def G(U, k):
    P = m.tri(U)
    W = (1 - k) * U + k * P / np.linalg.norm(P)
    W = m.antisym(W)
    return W / np.linalg.norm(W)


def part_a():
    O = np.array(table(8), dtype=float)
    phi = O[1:, 1:, 1:].copy()
    for a in range(7):
        for b in range(7):
            for c in range(7):
                if len({a, b, c}) < 3:
                    phi[a, b, c] = 0
    U = phi / np.linalg.norm(phi)
    lam = float(np.vdot(m.tri(U), U))
    n = U.size
    B = np.zeros((n, n))
    for i in range(n):
        e = np.zeros(n)
        e[i] = 1
        V = m.antisym(e.reshape(U.shape))
        V = V - np.vdot(V, U) * U
        W = m.antisym(m.dtri(U, V)) / lam
        W = W - np.vdot(W, U) * U
        B[:, i] = W.ravel()
    w = np.linalg.eigvalsh((B + B.T) / 2)
    log(f"(a) phi on R^7: lambda = {lam:.15f} (1/14 = {1/14:.15f}); asymmetry of the operator matrix {np.abs(B - B.T).max():.1e}")
    log(f"    non-zero eigenvalues of L on Lambda^3(R^7) (35-dim, minus the radial direction): "
        f"{dict(collections.Counter(np.round(w[np.abs(w) > 1e-9], 6).tolist()))}; zero eigenvalues: {int(np.sum(np.abs(w) <= 1e-9))} (of {n})")


def part_b():
    lam = float(np.vdot(m.tri(U0), U0))
    n = U0.size

    def L(v):
        V = m.antisym(v.reshape(U0.shape))
        V = V - np.vdot(V, U0) * U0
        W = m.antisym(m.dtri(U0, V)) / lam
        W = W - np.vdot(W, U0) * U0
        return W.ravel()
    op = LinearOperator((n, n), matvec=L, dtype=float)
    v0 = m.antisym(np.sin(np.arange(n, dtype=float) * 0.7 + 0.3).reshape(U0.shape)).ravel()
    w, X = eigsh(op, k=8, which="LA", v0=v0, tol=1e-10)
    lab = np.zeros(54, int)
    lab[24:34], lab[34:44], lab[44:54] = 1, 2, 3
    L3 = lab[:, None, None] * 100 + lab[None, :, None] * 10 + lab[None, None, :]
    log("(b) U*: eight largest tangent multipliers and sector weights of their eigenvectors")
    for i in np.argsort(-w):
        T = X[:, i].reshape(U0.shape)
        tot = float(np.sum(T * T))
        agg = collections.defaultdict(float)
        for key in np.unique(L3):
            s = float(np.sum(T[L3 == key] ** 2)) / tot
            ds = [int(d) for d in f"{key:03d}"]
            nh = ds.count(0)
            cps = {d for d in ds if d}
            typ = "hhh" if nh == 3 else ("h,V,V same copy" if nh == 1 and len(cps) == 1 else
                                         ("h,V,V different copies" if nh == 1 else ("VVV" if nh == 0 else "hhV")))
            agg[typ] += s
        log(f"    mu = {w[i]:.6f}: " + ", ".join(f"{k} {v:.4f}" for k, v in sorted(agg.items()) if v > 1e-6))
    D = []
    for c in range(3):
        T = np.zeros_like(U0)
        T[SAME[c]] = U0[SAME[c]]
        D.append(T.ravel() / np.linalg.norm(T))
    Q, _ = np.linalg.qr(np.array(D).T)
    ov = np.linalg.norm(Q.T @ X[:, np.argsort(-w)], axis=0)
    log(f"    overlap of these eigenvectors with the span of the three copy-weight directions: {np.round(ov, 4).tolist()}")


def part_c():
    log("(c) kappa = 0.3, trajectories")
    for sg in (1, -1):
        U = U0.copy()
        U[SAME[0]] *= 1 + sg * 1e-3
        U /= np.linalg.norm(U)
        for n in range(1, 3001):
            U = G(U, 0.3)
            if n in (100, 500, 3000):
                log(f"    copy1({'+' if sg > 0 else '-'}1e-3), n = {n}: {report(U)}")


def part_d():
    log("(d) kappa = 0.3, symmetry breaking and a second generic direction")
    U = U0.copy()
    U[SAME[0]] *= 1 - 1e-3
    U[SAME[1]] *= 1 + 1e-6
    U /= np.linalg.norm(U)
    for n in range(1, 6001):
        U = G(U, 0.3)
        if n in (3000, 6000):
            log(f"    copy1(-1e-3) + copy2(+1e-6), n = {n}: {report(U)}")
    V = m.antisym(np.sin(np.arange(U0.size, dtype=float) * 1.7 + 0.4).reshape(U0.shape))
    V -= np.vdot(V, U0) * U0
    V /= np.linalg.norm(V)
    for d in (1e-6, 1e-3, 1e-1):
        U = (U0 + d * V) / np.linalg.norm(U0 + d * V)
        for n in range(6000):
            U = G(U, 0.3)
        log(f"    gen'({d:g}), n = 6000: {report(U)}; fixed-point residual {np.linalg.norm(G(U, 0.3) - U):.1e}")


def main():
    log("Experiment 6c: supplementary computations for the 54-dim crystal and phi (no random numbers)")
    part_a()
    part_b()
    part_c()
    part_d()
    with open(OUT, "w", encoding="utf-8") as fh:
        fh.write("\n".join(_lines) + "\n")


if __name__ == "__main__":
    sys.exit(main())
