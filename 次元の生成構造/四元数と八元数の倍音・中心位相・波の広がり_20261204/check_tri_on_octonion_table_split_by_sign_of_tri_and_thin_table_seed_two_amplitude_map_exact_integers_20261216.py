#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Exact-integer check (no run of the engine): what a thin octonion multiplication table, added at every step,
does to the octonion multiplication table under Tri.

  Tri(X, Y, Z)_ijk = sum_pqr X_ipq Y_qjr Z_rpk ,   Tri(T) = Tri(T, T, T)

1. Tri(O8) cell by cell: on which cells of the table is it +6 times the table, on which -6 times.
2. Split the table O8 = A + B (A: the cells with ratio +6, B: the cells with ratio -6).
   Is the family  alpha*A + beta*B  closed under Tri ?  If yes, Tri is a map on the 2 numbers (alpha, beta);
   its 8 trilinear pieces Tri(X, Y, Z), X, Y, Z in {A, B}, are printed as (coefficient of A, coefficient of B).
3. The orbit of the pure table (alpha, beta) = (1, 1) and of the table with a thin table added at every step,
   (alpha, beta) -> Tri, then + eps*(1, 1) * max(|alpha|, |beta|), in exact fractions, 12 steps, eps = 1/10000.
Output: results/<this name>.txt
"""
import pathlib
import sys
from fractions import Fraction

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "三次元正方配列の積と自己無撞着_20261127"))
from bm_product_algebra_tables_v0 import make_mult_table  # noqa: E402

N = 8
R3 = [(i, j, k) for i in range(N) for j in range(N) for k in range(N)]


def tri3(X, Y, Z):
    R = [[[0] * N for _ in range(N)] for _ in range(N)]
    for i in range(N):
        for p in range(N):
            for q in range(N):
                a = X[i][p][q]
                if a == 0:
                    continue
                for j in range(N):
                    for r in range(N):
                        b = Y[q][j][r]
                        if b == 0:
                            continue
                        for k in range(N):
                            c = Z[r][p][k]
                            if c:
                                R[i][j][k] += a * b * c
    return R


def coeffs(R, A, B):
    """R = x*A + y*B ?  returns (x, y) or None."""
    xs = {Fraction(R[i][j][k], A[i][j][k]) for i, j, k in R3 if A[i][j][k]}
    ys = {Fraction(R[i][j][k], B[i][j][k]) for i, j, k in R3 if B[i][j][k]}
    off = any(R[i][j][k] for i, j, k in R3 if not A[i][j][k] and not B[i][j][k])
    if len(xs) == 1 and len(ys) == 1 and not off:
        return next(iter(xs)), next(iter(ys))
    return None


def main():
    out = []
    T = make_mult_table(N)
    R = tri3(T, T, T)
    A = [[[T[i][j][k] if R[i][j][k] == 6 * T[i][j][k] else 0 for k in range(N)] for j in range(N)] for i in range(N)]
    B = [[[T[i][j][k] - A[i][j][k] for k in range(N)] for j in range(N)] for i in range(N)]

    def kind(i, j, k):
        z = (i == 0) + (j == 0) + (k == 0)
        return {3: "(0,0,0)", 1: "one index is 0", 0: "no index is 0"}.get(z, "two indices 0")
    for name, M in (("A (Tri = +6 x table)", A), ("B (Tri = -6 x table)", B)):
        kinds = {}
        for i, j, k in R3:
            if M[i][j][k]:
                key = kind(i, j, k) + (" [which: %s]" % "ijk"[(i, j, k).index(0)] if kind(i, j, k) == "one index is 0" else "")
                kinds[key] = kinds.get(key, 0) + 1
        out.append(f"{name}: {sum(1 for c in R3 if M[c[0]][c[1]][c[2]])} cells  {dict(sorted(kinds.items()))}")
    out.append("")
    out.append("Trilinear pieces Tri(X, Y, Z) = x*A + y*B :")
    P = {}
    closed = True
    for nx, X in (("A", A), ("B", B)):
        for ny, Y in (("A", A), ("B", B)):
            for nz, Z in (("A", A), ("B", B)):
                c = coeffs(tri3(X, Y, Z), A, B)
                P[nx + ny + nz] = c
                closed = closed and c is not None
                out.append(f"  Tri({nx},{ny},{nz}) = {c}")
    out.append(f"family alpha*A + beta*B closed under Tri: {closed}")
    if closed:
        def step(al, be):
            x = y = Fraction(0)
            for key, (cx, cy) in P.items():
                w = Fraction(1)
                for ch in key:
                    w *= al if ch == "A" else be
                x += cx * w
                y += cy * w
            return x, y
        # polynomial form
        mono = {}
        for key, (cx, cy) in P.items():
            m = key.count("A")
            mono.setdefault(m, [Fraction(0), Fraction(0)])
            mono[m][0] += cx
            mono[m][1] += cy
        out.append("alpha' = " + " + ".join(f"({mono[m][0]}) a^{m} b^{3 - m}" for m in sorted(mono, reverse=True)))
        out.append("beta'  = " + " + ".join(f"({mono[m][1]}) a^{m} b^{3 - m}" for m in sorted(mono, reverse=True)))
        out.append("")
        for label, eps in (("no seed", Fraction(0)), ("thin table added at every step, eps = 1/10000", Fraction(1, 10000))):
            out.append(f"orbit, {label} (values divided by max(|alpha|,|beta|) after each step; ratio beta/alpha):")
            al, be = Fraction(1), Fraction(1)
            for s in range(1, 13):
                al, be = step(al, be)
                m = max(abs(al), abs(be))
                al, be = al / m, be / m
                al, be = al + eps, be + eps
                out.append(f"  step {s:2d}: alpha = {float(al):+.12f}  beta = {float(be):+.12f}  beta/alpha = {float(be / al):+.12f}")
    text = "\n".join(out) + "\n"
    (HERE / "results" / (pathlib.Path(__file__).stem + ".txt")).write_text(text, encoding="utf-8")
    print(text)


if __name__ == "__main__":
    main()
