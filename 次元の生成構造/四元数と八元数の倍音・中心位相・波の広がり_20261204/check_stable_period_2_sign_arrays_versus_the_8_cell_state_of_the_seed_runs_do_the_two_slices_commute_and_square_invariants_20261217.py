#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Check (no run of the engine): is the initial value of 2026-12-16 (a stable period-2 sign array on 8 cells)
the same kind of state as the 8-cell state that the seed runs of the paper [S] fell into?

  Tri(T)_ijk = sum_pqr T_ipq T_qjr T_rpk;   (M_j)_ik = T_ijk  (index 2 = label of the 2x2 matrix).

[S] section 8.2 describes its 8-cell state as M_j = a_j I + b_j J  (J = [[0,1],[-1,0]]): two matrices that
commute (the form of two complex numbers).  Whether the two slices commute does not depend on the reading:
  M_p -> A M_p A^-1 keeps [M_0, M_1] = 0, and an orthogonal mixing of the labels maps the pair to combinations
  of the same two matrices, so it keeps it too.
So "[M_0, M_1] = 0 or not" separates states that no change of reading can map to each other.

Part 1 (exact integers): the 40 sign arrays of 2x2x2 that lie on a periodic orbit (classes of 2026-12-16).
  For each: [M_0, M_1], M_0^2, M_1^2, the combinations M_0 +- M_1, and the two quadratic quantities that do not
  depend on the reading, I1 = sum_p tr(M_p M_p) = sum T_ipq T_qpi and I2 = sum_p tr(M_p)^2,
  before and after Tri, and the ratio I1(Tri T) / I1(T)^3 (does not depend on the reading nor on the magnitude).
Part 2 (saved states of [S], 512 bit): the 8 large cells of the runs
  runs/n8_no_seed_controls_same_conditions_as_seed_every_step_to_40000_20261215/tau5000_bg_seed{1,2}__no_seed
  at the first saved steps.  The 8 cells are divided by the largest of them (a division on the readout side only;
  the state is not changed).  Reported: the distance from the form a_j I + b_j J, the size of [M_0, M_1] relative
  to |M_0||M_1|, delta = ln(|xi+|/|xi-|) with xi+ = (a0 - b1) + i(b0 + a1), xi- = (a0 + b1) + i(a1 - b0),
  g(delta) = -2 - 2 log2 cosh(delta), and I1, I2 of the scaled cells.
Output: results/<this name>.txt
"""
import itertools
import pathlib
import sys
from fractions import Fraction

import mpmath as mp

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from readout_inner_8x8x8_factor_tri_decomposition_20261214 import read_low_cells  # noqa: E402

R2 = range(2)
RUNS = (HERE / "unified_engine_v2" / "bigexp_v0_4_sparse_seed_every_step" / "runs"
        / "n8_no_seed_controls_same_conditions_as_seed_every_step_to_40000_20261215")


def tri(T):
    return [[[sum(T[i][p][q] * T[q][j][r] * T[r][p][k] for p in R2 for q in R2 for r in R2)
              for k in R2] for j in R2] for i in R2]


def arr(s):
    return [[[s[4 * i + 2 * j + k] for k in R2] for j in R2] for i in R2]


def flat(T):
    return tuple(T[i][j][k] for i in R2 for j in R2 for k in R2)


def slice_j(T, j):
    return [[T[i][j][k] for k in R2] for i in R2]


def mul(A, B):
    return [[sum(A[i][q] * B[q][k] for q in R2) for k in R2] for i in R2]


def sub(A, B):
    return [[A[i][k] - B[i][k] for k in R2] for i in R2]


def add(A, B):
    return [[A[i][k] + B[i][k] for k in R2] for i in R2]


def I1(T):
    return sum(T[i][p][q] * T[q][p][i] for i in R2 for p in R2 for q in R2)


def I2(T):
    return sum((T[0][p][0] + T[1][p][1]) ** 2 for p in R2)


def period_and_class(s):
    T = arr(s)
    cur, seen = T, []
    for n in range(1, 5):
        cur = tri(cur)
        f = flat(cur)
        if all(v == 0 for v in f):
            return None
        mags = {abs(v) for v in f}
        if len(mags) != 1:
            return None
        m = mags.pop()
        signs = tuple(v // m for v in f)
        if signs == tuple(s):
            return n
        seen.append(signs)
    return None


def part1(out):
    out.append("Part 1. The sign arrays of 2x2x2 on a periodic orbit (exact integers)")
    groups = {}
    for s in itertools.product((1, -1), repeat=8):
        per = period_and_class(s)
        if per is None:
            continue
        T = arr(s)
        M0, M1 = slice_j(T, 0), slice_j(T, 1)
        com = sub(mul(M0, M1), mul(M1, M0))
        R = tri(T)
        i1, i2, j1, j2 = I1(T), I2(T), I1(R), I2(R)
        key = (per, sum(s), tuple(map(tuple, com)) == ((0, 0), (0, 0)),
               tuple(map(tuple, mul(M0, M0))), tuple(map(tuple, mul(M1, M1))) , i1, i2, j1, j2,
               (str(Fraction(j1, i1 ** 3)) if i1 else "I1 = 0"))
        groups.setdefault(key[:3] + key[5:], []).append((s, M0, M1, com))
    out.append("period | sum | [M0,M1] = 0 | I1 | I2 | I1 after Tri | I2 after Tri | I1(Tri)/I1^3 | arrays | example")
    for key in sorted(groups, key=lambda k: (k[0], -abs(k[1]), k[2])):
        ex = groups[key][0]
        out.append(" | ".join(str(v) for v in key) + f" | {len(groups[key])} | {ex[0]}")
        out.append(f"      example: M0 = {ex[1]}, M1 = {ex[2]}, [M0,M1] = {ex[3]}, M0^2 = {mul(ex[1], ex[1])}, M1^2 = {mul(ex[2], ex[2])},"
                   f" M0+M1 = {add(ex[1], ex[2])}, M0-M1 = {sub(ex[1], ex[2])},"
                   f" (M0+M1)(M0-M1)+(M0-M1)(M0+M1) = {add(mul(add(ex[1], ex[2]), sub(ex[1], ex[2])), mul(sub(ex[1], ex[2]), add(ex[1], ex[2])))}")
    out.append("")


def part2(out):
    mp.mp.prec = 600
    out.append("Part 2. The 8-cell states of [S] (saved states, 512 bit; cells divided by the largest one on the readout side)")
    for name in ("tau5000_bg_seed1__no_seed", "tau5000_bg_seed2__no_seed"):
        files = sorted((RUNS / name / "states").glob("state_tau_*.tri2"))[:3]
        for f in files:
            cells = read_low_cells(str(f), 8)
            big = sorted(cells.items(), key=lambda kv: -(abs(kv[1][0]).bit_length() + kv[1][1]))[:8]
            idx = sorted(k for k, _ in big)
            I = sorted({k[0] for k in idx}); Jx = sorted({k[1] for k in idx}); K = sorted({k[2] for k in idx})
            nxt = sorted(cells.items(), key=lambda kv: -(abs(kv[1][0]).bit_length() + kv[1][1]))[8]
            top = max(abs(m).bit_length() + e for _, (m, e) in big)
            gap = top - (abs(nxt[1][0]).bit_length() + nxt[1][1])
            val = {k: mp.mpf(m) * mp.mpf(2) ** (e - top) for k, (m, e) in big}
            T = [[[val[(I[i], Jx[j], K[k])] for k in R2] for j in R2] for i in R2]
            M0, M1 = slice_j(T, 0), slice_j(T, 1)
            com = sub(mul(M0, M1), mul(M1, M0))
            nrm = lambda A: mp.sqrt(sum(A[i][k] ** 2 for i in R2 for k in R2))
            ab = []
            dev = mp.mpf(0)
            for M in (M0, M1):
                a = (M[0][0] + M[1][1]) / 2
                b = (M[0][1] - M[1][0]) / 2
                ab.append((a, b))
                dev = max(dev, mp.sqrt((M[0][0] - a) ** 2 + (M[1][1] - a) ** 2 + (M[0][1] - b) ** 2 + (M[1][0] + b) ** 2) / nrm(M))
            (a0, b0), (a1, b1) = ab
            xp = mp.mpc(a0 - b1, b0 + a1)
            xm = mp.mpc(a0 + b1, a1 - b0)
            delta = mp.log(abs(xp) / abs(xm))
            g = -2 - 2 * mp.log(mp.cosh(delta), 2)
            out.append(f"  {name} {f.name}: large cells i in {I}, j in {Jx}, k in {K}; next cell is about 10^{len(str(gap)) - 1} bits below (gap of the exponents of 2, {len(str(gap))} decimal digits)")
            out.append(f"     distance from the form a_j I + b_j J (relative): {mp.nstr(dev, 6)};  |[M0,M1]| / (|M0||M1|) = {mp.nstr(nrm(com) / (nrm(M0) * nrm(M1)), 6)}")
            out.append(f"     delta = {mp.nstr(delta, 15)};  g(delta) = {mp.nstr(g, 15)};  I1 = {mp.nstr(I1(T), 15)}, I2 = {mp.nstr(I2(T), 15)}, I1/I2 = {mp.nstr(I1(T) / I2(T), 15)}")
            out.append(f"     cells (i,j,k order 000..111, scaled): {[mp.nstr(v, 8) for v in flat(T)]}")
    out.append("")


def main():
    out = []
    part1(out)
    part2(out)
    text = "\n".join(out) + "\n"
    (HERE / "results" / (pathlib.Path(__file__).stem + ".txt")).write_text(text, encoding="utf-8")
    print(text)


if __name__ == "__main__":
    main()
