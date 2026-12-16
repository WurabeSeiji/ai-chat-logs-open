#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Checks on the 2x2x2 space W x W x W of the paper (W: real unit e0 and the equal sum of the 7 imaginary units).
No run of the engine.

1. Exact integers.  With g0 = e0 and g1 = (0,1,1,1,1,1,1,1) (g1.g1 = 7), an 8x8x8 array
   T = sum t_abc g_a x g_b x g_c  satisfies  Tri(T) = sum t'_abc g_a x g_b x g_c  with
   t'_abc = sum_pqr t_apq t_qbr t_rpc G_p G_q G_r ,  G = (1, 7).
   (In the orthonormal basis e0, g1/sqrt(7) this is the plain Tri of a 2x2x2 array.)
2. Exact fractions.  n = (7,-1,-1,-1,-1,-1,-1,-1) is orthogonal to the seed direction.  For every q = a g0 + b g1,
   A = n x q x n satisfies  Tri(A + e*1) = (q.q)(n.n)^2 A + 512 e^3 * 1 :  the direction of A does not move for any q.
3. Double precision, orthonormal 2x2x2 coordinates.  The map of one step with a seed of fixed relative size eta
   (seed norm / state norm), x -> Tri(x + sign*eta*|x|*S/|S|), followed by division by the norm ONLY TO READ the
   direction.  Its Jacobian at A(q) = n x q x n (unit q at angle phi): absolute values of the eigenvalues.
   An eigenvalue above 1 means that the state moves away from A(q); 1 means neutral; below 1 means it returns.
Output: results/<this name>.txt
"""
import itertools
import math
import pathlib
from fractions import Fraction

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
N = 8
G0 = [1] + [0] * 7
G1 = [0] + [1] * 7
NV = [7] + [-1] * 7


def tri(T):
    T = np.array(T, dtype=object)
    return np.einsum("ipq,qjr,rpk->ijk", T, T, T)


def outer3(p, q, r):
    return np.array([[[p[i] * q[j] * r[k] for k in range(N)] for j in range(N)] for i in range(N)], dtype=object)


def part1(out):
    g = (G0, G1)
    G = (1, 7)
    ok = True
    tests = [[[[1, 2], [3, 4]], [[5, 6], [7, 8]]], [[[1, 0], [0, -1]], [[0, 2], [-3, 0]]], [[[2, -1], [1, 1]], [[-1, 3], [1, -2]]]]
    for t in tests:
        T = sum(t[a][b][c] * outer3(g[a], g[b], g[c]) for a, b, c in itertools.product(range(2), repeat=3))
        t2 = [[[sum(t[a][p][q] * t[q][b][r] * t[r][p][c] * G[p] * G[q] * G[r] for p, q, r in itertools.product(range(2), repeat=3))
                for c in range(2)] for b in range(2)] for a in range(2)]
        T2 = sum(t2[a][b][c] * outer3(g[a], g[b], g[c]) for a, b, c in itertools.product(range(2), repeat=3))
        same = bool(np.all(tri(T) == T2))
        ok = ok and same
        out.append(f"1. reduction, t = {t}: Tri(T) equals the embedded t' exactly: {same}")
    return ok


def part2(out):
    ones = outer3([1] * N, [1] * N, [1] * N)
    for a, b in ((1, 0), (0, 1), (1, 1), (2, -3), (-7, 5)):
        q = [a * G0[i] + b * G1[i] for i in range(N)]
        A = outer3(NV, q, NV)
        qq = sum(x * x for x in q)
        nn = sum(x * x for x in NV)
        for e in (Fraction(1, 10000), Fraction(-3, 7)):
            lhs = tri(A + e * ones)
            rhs = qq * nn * nn * A + 512 * e ** 3 * ones
            out.append(f"2. q = {a} g0 + {b} g1, e = {e}: Tri(A + e*1) = (q.q)(n.n)^2 A + 512 e^3 * 1 exactly: {bool(np.all(lhs == rhs))}")


def part3(out):
    s = np.array([1.0, math.sqrt(7.0)])
    S = np.einsum("a,b,c->abc", s, s, s)
    S /= np.linalg.norm(S)
    n = np.array([math.sqrt(7.0), -1.0]) / math.sqrt(8.0)

    def tri2(x):
        return np.einsum("apq,qbr,rpc->abc", x, x, x)

    def step(v, eta):
        x = v.reshape(2, 2, 2)
        y = tri2(x + eta * np.linalg.norm(x) * S)
        return (y / np.linalg.norm(y)).ravel()

    out.append("3. |eigenvalues| of the Jacobian of one step (direction only) at A(q) = n x q x n, q = (cos phi, sin phi) in (e0, u):")
    out.append("   observed destinations: +eps 1/10000: q = 1 : -0.77695 * sqrt(7)/7 ... see the columns 'phi of the runs' below")
    for eta in (1.3e-3, -1.3e-3, 2.0e-5, -2.0e-5):
        out.append(f"   eta = {eta:+.1e}")
        for deg in range(-90, 91, 15):
            phi = math.radians(deg)
            q = np.array([math.cos(phi), math.sin(phi)])
            v0 = np.einsum("a,b,c->abc", n, q, n).ravel()
            h = 1e-6
            J = np.zeros((8, 8))
            for m in range(8):
                d = np.zeros(8)
                d[m] = h
                J[:, m] = (step(v0 + d, eta) - step(v0 - d, eta)) / (2 * h)
            ev = sorted(abs(np.linalg.eigvals(J)), reverse=True)
            out.append(f"     phi = {deg:+4d} deg: " + "  ".join(f"{x:.6f}" for x in ev))
    # the two eigenvalues near 1: is  |eigenvalue| - 1 = eta * (q . s_hat)  (s_hat: the unit vector of the seed direction) ?
    sh = s / np.linalg.norm(s)
    out.append("   (|eigenvalue| - 1) / (eta * q.s_hat) for the pair of eigenvalues that is not 1 (1 if the formula holds):")
    for eta in (1.3e-3, -1.3e-3, 2.0e-5):
        vals = []
        for deg in (-90, -64.058, -45, 0, 30, 89.952):
            phi = math.radians(deg)
            q = np.array([math.cos(phi), math.sin(phi)])
            v0 = np.einsum("a,b,c->abc", n, q, n).ravel()
            h = 1e-6
            J = np.zeros((8, 8))
            for m in range(8):
                d = np.zeros(8)
                d[m] = h
                J[:, m] = (step(v0 + d, eta) - step(v0 - d, eta)) / (2 * h)
            ev = sorted(abs(np.linalg.eigvals(J)), key=lambda x: abs(x - 1.0), reverse=True)
            pair = [x for x in ev if abs(x - 1.0) < 0.5 and abs(x - 1.0) > 1e-9][:1]
            vals.append(f"phi={deg:+.3f}: {(pair[0] - 1.0) / (eta * float(q @ sh)):.4f}" if pair else f"phi={deg:+.3f}: -")
        out.append(f"     eta = {eta:+.1e}: " + "   ".join(vals))
    out.append(f"   q is orthogonal to the seed direction at phi = {math.degrees(math.atan2(-1.0, math.sqrt(7.0))):+.3f} deg")
    # q of the runs, from the ratio (component at index 0) : (each component at indices 1-7) of the vector of index j
    for name, ratio in (("+eps 1/10000  (1 : -0.77695)", -0.77695), ("-eps 1/10000  (1 : 450.66)", 450.66)):
        phi = math.degrees(math.atan2(ratio * math.sqrt(7.0), 1.0))
        out.append(f"   phi of the runs: {name}: phi = {phi:+.3f} deg")


def main():
    out = []
    part1(out)
    part2(out)
    part3(out)
    text = "\n".join(out) + "\n"
    (HERE / "results" / (pathlib.Path(__file__).stem + ".txt")).write_text(text, encoding="utf-8")
    print(text)


if __name__ == "__main__":
    main()
