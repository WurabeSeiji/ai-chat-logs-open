#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Exact-integer check (no run of the engine): the 16 sign arrays 2x2x2 (cells +-1) that Tri maps to a sign array
and around which no disturbance grows (the classes of
check_all_256_sign_arrays_2x2x2_equal_magnitude_tri_orbits_and_stability_exact_integers_20261216.py).

For each array B and its image B' = Tri(B)/|lambda|:
  - which cells change sign (in the order ijk = 000, 001, 010, 011, 100, 101, 110, 111);
  - reading the 8 cells as an octonion x = sum B_c e_c (c = 4i + 2j + k, Cayley-Dickson units of the module of
    2026-11-27): is B' = conj(x), -conj(x), x, -x ?   x*x and x*conj(x);
  - reading them as a pair of quaternions (a, b) = (cells with i = 0, cells with i = 1), and likewise split by j
    and by k: is the second the conjugate of the first up to sign ?  a*conj(a), a*b, a*conj(b).
Output: results/<this name>.txt
"""
import itertools
import pathlib
import sys

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "三次元正方配列の積と自己無撞着_20261127"))
from bm_product_algebra_tables_v0 import cd_mul  # noqa: E402


def tri(T):
    return np.einsum("ipq,qjr,rpk->ijk", T, T, T)


def conj(v):
    return [v[0]] + [-x for x in v[1:]]


def main():
    out = []
    arrays = [np.array(s, dtype=np.int64).reshape(2, 2, 2) for s in itertools.product((1, -1), repeat=8)]
    chosen = []
    for B in arrays:
        R = tri(B)
        mags = set(abs(int(v)) for v in R.ravel())
        if len(mags) != 1 or 0 in mags:
            continue
        lam = mags.pop()
        B1 = R // lam
        R2 = tri(B1)
        m2 = set(abs(int(v)) for v in R2.ravel())
        if len(m2) != 1 or 0 in m2:
            continue
        B2 = R2 // m2.pop()
        fixed = bool(np.all(B1 == B))
        per2 = bool(np.all(B2 == B)) and not fixed
        if not (fixed or per2):
            continue
        # keep only the classes where no disturbance grows: rank-1 fixed arrays and the period-2 arrays with sum 0
        rank1 = all(np.linalg.matrix_rank(np.moveaxis(B, ax, 0).reshape(2, 4)) == 1 for ax in range(3))
        if (fixed and rank1) or (per2 and int(B.sum()) == 0):
            chosen.append((B, B1, lam, "fixed, product of three vectors" if fixed else "period 2, sum 0"))
    out.append(f"{len(chosen)} arrays")
    for B, B1, lam, kind in chosen:
        x = [int(v) for v in B.ravel()]
        y = [int(v) for v in B1.ravel()]
        flips = "".join("x" if a != b else "." for a, b in zip(x, y))
        rel = [name for name, z in (("x", x), ("-x", [-v for v in x]), ("conj(x)", conj(x)), ("-conj(x)", [-v for v in conj(x)])) if z == y]
        xx = cd_mul(x, x)
        line = f"{kind:32s} lambda={lam}  B={x}  flipped cells={flips}  image as octonion: {rel or 'none of x, -x, conj(x), -conj(x)'}  x*x={xx}"
        pieces = []
        for ax, nm in ((0, "i"), (1, "j"), (2, "k")):
            a = [int(v) for v in np.take(B, 0, axis=ax).ravel()]
            b = [int(v) for v in np.take(B, 1, axis=ax).ravel()]
            relq = [n for n, z in (("b=a", a), ("b=-a", [-v for v in a]), ("b=conj(a)", conj(a)), ("b=-conj(a)", [-v for v in conj(a)])) if z == b]
            a1 = [int(v) for v in np.take(B1, 0, axis=ax).ravel()]
            b1 = [int(v) for v in np.take(B1, 1, axis=ax).ravel()]
            # relational reading u = a^-1 b = conj(a) b / |a|^2 (|a|^2 = 4), before and after Tri
            u = [v // 4 if v % 4 == 0 else v / 4 for v in cd_mul(conj(a), b)]
            u1 = [v // 4 if v % 4 == 0 else v / 4 for v in cd_mul(conj(a1), b1)]
            pieces.append(f"split by {nm}: a={a} b={b} {relq or ['no simple relation']} a*conj(b)={cd_mul(a, conj(b))}"
                          f"  u=a^-1 b={u}  after Tri: u={u1}  ({'u -> conj(u)' if u1 == conj(u) and u1 != u else 'u unchanged' if u1 == u else 'other'})")
        out.append(line)
        for p in pieces:
            out.append("      " + p)
    text = "\n".join(out) + "\n"
    (HERE / "results" / (pathlib.Path(__file__).stem + ".txt")).write_text(text, encoding="utf-8")
    print(text)


if __name__ == "__main__":
    main()
