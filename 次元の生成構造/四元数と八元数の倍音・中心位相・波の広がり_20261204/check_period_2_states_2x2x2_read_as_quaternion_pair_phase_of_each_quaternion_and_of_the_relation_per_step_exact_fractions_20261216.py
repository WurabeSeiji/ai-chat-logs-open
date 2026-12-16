#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Exact check in fractions (no run of the engine): the 8 stable period-2 sign arrays of the 2x2x2 system read as
a pair of quaternions (a, b), split by index 1, 2 or 3.  How the phase moves in one Tri and in the next one:
  wa = a^-1 a1,  wb = b^-1 b1   (a1, b1: the pair of Tri(T); a1 = a*wa, b1 = b*wb)  -- each quaternion by itself
  u  = a^-1 b,   u1 = a1^-1 b1                                                       -- the relation of the pair
and the same for the second step (a1 -> a2).  A quaternion q = |q| (cos phi + n sin phi): the real part over |q|
is cos phi, the imaginary part gives the axis n.
DECLARED DIVISIONS: by |a|^2, |b|^2, |a1|^2, |b1|^2 in the inverses.  Nothing else is divided.
Also one state with a real part in u (A = shear [[1,1],[0,1]] on index 1, inverse transpose on index 3).
Output: results/<this name>.txt
"""
import itertools
import pathlib
import sys
from fractions import Fraction as F

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parent / "三次元正方配列の積と自己無撞着_20261127"))
from bm_product_algebra_tables_v0 import cd_mul  # noqa: E402
import check_period_2_states_2x2x2_with_real_part_in_u_is_tri_conjugation_or_sign_flip_exact_fractions_20261216 as P  # noqa: E402

R2 = range(2)


def inv_mul(a, b):
    n = sum(v * v for v in a)
    return [v / n for v in cd_mul(P.conj(a), b)]


def line(T, ax):
    T1 = P.tri(T); T2 = P.tri(T1)
    (a, b), (a1, b1), (a2, b2) = P.split(T, ax), P.split(T1, ax), P.split(T2, ax)
    s = P.show
    return (f"split by index {ax + 1}: a={s(a)} b={s(b)}\n"
            f"       step 1: wa={s(inv_mul(a, a1))} wb={s(inv_mul(b, b1))}   step 2: wa={s(inv_mul(a1, a2))} wb={s(inv_mul(b1, b2))}\n"
            f"       u={s(inv_mul(a, b))}  u1={s(inv_mul(a1, b1))}  u2={s(inv_mul(a2, b2))}")


def main():
    out = []
    bases = []
    for sgn in itertools.product((1, -1), repeat=8):
        T = [[[F(sgn[4 * i + 2 * j + k]) for k in R2] for j in R2] for i in R2]
        f0, f1 = P.flat(T), P.flat(P.tri(T))
        if len(set(abs(v) for v in f1)) == 1 and f1[0] != 0 and sum(f0) == 0 and \
                "".join("x" if (x > 0) != (y > 0) else "." for x, y in zip(f0, f1)) == ".x.xx.x.":
            bases.append((sgn, T))
    out.append(f"{len(bases)} stable period-2 sign arrays (flipped cells 1,3,4,6)")
    for sgn, T in bases:
        out.append(f"array {sgn}")
        for ax in range(3):
            out.append("  " + line(T, ax))
    out.append("")
    out.append("one state with a real part in u: first array, A = shear [[1,1],[0,1]] on index 1, A^-T on index 3")
    A = P.mat([[1, 1], [0, 1]]); I2 = P.mat([[1, 0], [0, 1]])
    Tp = P.act(A, I2, P.inv_transpose(A), bases[0][1])
    out.append(f"cells {P.show(P.flat(Tp))}")
    for ax in range(3):
        out.append("  " + line(Tp, ax))
    text = "\n".join(out) + "\n"
    (HERE / "results" / (pathlib.Path(__file__).stem + ".txt")).write_text(text, encoding="utf-8")
    print(text)


if __name__ == "__main__":
    main()
