#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Exact-integer check (no run of the engine): Tri of the multiplication tables of the complex numbers (2x2x2),
the quaternions (4x4x4) and the octonions (8x8x8), and of the variants with a conjugate.

  Tri(T)_ijk = sum_pqr T_ipq T_qjr T_rpk      (the formula of the paper, eq. (1))

Tables: T[a][b][c] with e_a e_b = sum_c T[a][b][c] e_c (Cayley-Dickson, the module of 2026-11-27).
Variants: conj(e_a) e_b, e_a conj(e_b), conj(e_a e_b)  (signs of the imaginary units flipped in one slot).
For each table: is Tri(T) = lambda T ?  lambda, the number of nonzero cells of Tri(T), and the sum of all cells
(the component along the uniform seed direction).  Also the 2x2x2 complex table put into indices {0,1} of 8x8x8.
Output: results/<this name>.txt
"""
import pathlib
import sys
from fractions import Fraction

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "三次元正方配列の積と自己無撞着_20261127"))
from bm_product_algebra_tables_v0 import make_mult_table  # noqa: E402


def tri(T):
    N = len(T)
    R = [[[0] * N for _ in range(N)] for _ in range(N)]
    for i in range(N):
        for p in range(N):
            for q in range(N):
                a = T[i][p][q]
                if a == 0:
                    continue
                for j in range(N):
                    for r in range(N):
                        b = T[q][j][r]
                        if b == 0:
                            continue
                        for k in range(N):
                            c = T[r][p][k]
                            if c:
                                R[i][j][k] += a * b * c
    return R


def flip(T, slot):
    """Sign of the imaginary units (index >= 1) flipped in one slot: 0 = conj(a) b, 1 = a conj(b), 2 = conj(a b)."""
    N = len(T)
    return [[[T[a][b][c] * (-1 if (a, b, c)[slot] >= 1 else 1) for c in range(N)] for b in range(N)] for a in range(N)]


def describe(name, T, out):
    N = len(T)
    R = tri(T)
    cells = [(T[i][j][k], R[i][j][k]) for i in range(N) for j in range(N) for k in range(N)]
    ratios = {Fraction(r, t) for t, r in cells if t != 0}
    outside = sum(1 for t, r in cells if t == 0 and r != 0)
    prop = (len(ratios) == 1 and outside == 0)
    lam = next(iter(ratios)) if prop else None
    out.append(f"{name:42s} N={N}  nonzero(T)={sum(1 for t, _ in cells if t)}  nonzero(Tri)={sum(1 for _, r in cells if r)}"
               f"  sum(T)={sum(t for t, _ in cells)}  sum(Tri)={sum(r for _, r in cells)}"
               f"  Tri=lambda*T: {'yes, lambda=' + str(lam) if prop else 'no'}"
               + ("" if prop else f"  ratios on the cells of T={sorted(ratios)}  nonzero cells of Tri outside T={outside}"))
    return R


def main():
    out = []
    for N, nm in ((2, "complex"), (4, "quaternion"), (8, "octonion")):
        T = make_mult_table(N)
        describe(f"{nm} a*b", T, out)
        describe(f"{nm} conj(a)*b", flip(T, 0), out)
        describe(f"{nm} a*conj(b)", flip(T, 1), out)
        describe(f"{nm} conj(a*b)", flip(T, 2), out)
    C = make_mult_table(2)
    for nm, src in (("complex a*b in indices {0,1} of 8x8x8", C), ("complex conj(a)*b in {0,1} of 8x8x8", flip(C, 0))):
        E = [[[src[a][b][c] if max(a, b, c) < 2 else 0 for c in range(8)] for b in range(8)] for a in range(8)]
        describe(nm, E, out)
    text = "\n".join(out) + "\n"
    (HERE / "results" / (pathlib.Path(__file__).stem + ".txt")).write_text(text, encoding="utf-8")
    print(text)


if __name__ == "__main__":
    main()
