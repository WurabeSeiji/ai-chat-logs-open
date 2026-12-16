#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Exact check in fractions (no run of the engine): the 8 cells of a 2x2x2 state read as ONE octonion x, and the
relation between a state and its next step x1 = Tri(x):  x1 = x * wR  and  x1 = wL * x,
  wR = conj(x) x1 / |x|^2 ,  wL = x1 conj(x) / |x|^2      (DECLARED DIVISION: by |x|^2; nothing else is divided).
The real part of w over |w| is the cosine of the angle between x and x1 as 8-vectors (independent of which cell
is read as the real unit); the imaginary part of w is the axis, and it depends on the reading.

Part 1: the sign arrays (8 stable fixed, 8 stable period 2 with flipped cells 1,3,4,6, 4 unstable period 2 with
        sum 0), reading c = 4i + 2j + k; x * wR = x1 is verified; w of the second step is compared with conj(wR).
Part 2: the same 8 stable period-2 arrays with the 6 orders of the three indices as the reading (which index
        carries 4, 2, 1): does wR stay a pure imaginary unit, and which axis is it.
Part 3: the 192 period-2 states made from the 8 arrays by the changes that commute with Tri (see
        check_period_2_states_2x2x2_with_real_part_in_u_is_tri_conjugation_or_sign_flip_exact_fractions_20261216.py):
        cosine squared of the angle between x and x1, and of the second step.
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
tri, act, inv_transpose, conj, show = P.tri, P.act, P.inv_transpose, P.conj, P.show


def read(T, order=(0, 1, 2)):
    """octonion components: unit number c = 4*idx[order[0]] + 2*idx[order[1]] + idx[order[2]]"""
    x = [None] * 8
    for i, j, k in itertools.product(R2, R2, R2):
        idx = (i, j, k)
        x[4 * idx[order[0]] + 2 * idx[order[1]] + idx[order[2]]] = T[i][j][k]
    return x


def rel(x, x1):
    n = sum(v * v for v in x)
    return [v / n for v in cd_mul(conj(x), x1)], [v / n for v in cd_mul(x1, conj(x))]


def main():
    out = []
    groups = {"stable fixed": [], "stable period 2 (flipped cells 1,3,4,6)": [], "unstable period 2, sum 0 (flipped cells 0,2,5,7)": []}
    for s in itertools.product((1, -1), repeat=8):
        T = [[[F(s[4 * i + 2 * j + k]) for k in R2] for j in R2] for i in R2]
        f0, f1 = P.flat(T), P.flat(tri(T))
        if len(set(abs(v) for v in f1)) != 1 or f1[0] == 0:
            continue
        flipped = "".join("x" if (a > 0) != (b > 0) else "." for a, b in zip(f0, f1))
        f2 = P.flat(tri(tri(T)))
        if not all(b * f0[0] == f2[0] * a for a, b in zip(f0, f2)):
            continue
        rank1 = all(P.rank(P.split(T, ax)) == 1 for ax in range(3))
        if flipped == "........" and rank1:
            groups["stable fixed"].append(T)
        elif flipped == ".x.xx.x." and sum(f0) == 0:
            groups["stable period 2 (flipped cells 1,3,4,6)"].append(T)
        elif flipped == "x.x..x.x" and sum(f0) == 0:
            groups["unstable period 2, sum 0 (flipped cells 0,2,5,7)"].append(T)

    out.append("Part 1. Sign arrays, reading c = 4i + 2j + k.  x1 = Tri(x), x2 = Tri(x1).")
    for name, Ts in groups.items():
        out.append(f"  {name}: {len(Ts)} arrays")
        for T in Ts:
            T1 = tri(T); T2 = tri(T1)
            x, x1, x2 = read(T), read(T1), read(T2)
            wR, wL = rel(x, x1)
            ok = cd_mul(x, wR) == x1 and cd_mul(wL, x) == x1
            w2R, _ = rel(x1, x2)
            n1 = sum(v * v for v in wR)
            second = "second step wR2 = |.|^2-multiple of conj(wR)" if all(a * conj(wR)[0 if wR[0] else next(i for i, v in enumerate(wR) if v)] == b * w2R[0 if wR[0] else next(i for i, v in enumerate(wR) if v)] for a, b in zip(w2R, conj(wR))) else "second step: not a multiple of conj(wR)"
            out.append(f"    x={show(x)}  wR={show(wR)}  wL={show(wL)}  |wR|^2={n1}  x*wR=x1 and wL*x=x1: {ok}  {second}")
    out.append("")

    out.append("Part 2. The 8 stable period-2 arrays under the 6 readings (which index carries 4, 2, 1).")
    tally = {}
    for T in groups["stable period 2 (flipped cells 1,3,4,6)"]:
        T1 = tri(T)
        for order in itertools.permutations(range(3)):
            wR, wL = rel(read(T, order), read(T1, order))
            n = sum(v * v for v in wR)
            unit = [v / wR[0] if False else v for v in wR]
            kind = ("pure imaginary" if wR[0] == 0 else "has real part") + f", |wR|^2={n}, nonzero components at units {[i for i, v in enumerate(unit) if v != 0]}"
            tally.setdefault((order, kind), 0)
            tally[(order, kind)] += 1
    for (order, kind), c in sorted(tally.items()):
        out.append(f"  reading (index carrying 4,2,1) = {tuple(o + 1 for o in order)}: {c} arrays: wR {kind}")
    out.append("")

    out.append("Part 3. The 192 period-2 states made from the 8 stable arrays: cos^2 of the angle between x and x1")
    out.append("        (= (x.x1)^2/(|x|^2|x1|^2), exact), its sign, and the same for the second step.")
    cs = {}
    back = 0
    total = 0
    for T0 in groups["stable period 2 (flipped cells 1,3,4,6)"]:
        for (na, A), (nb, B) in itertools.product(P_AS.items(), P_BS.items()):
            T = act(A, B, inv_transpose(A), T0)
            T1 = tri(T); T2 = tri(T1)
            x, x1, x2 = P.flat(T), P.flat(T1), P.flat(T2)
            d = sum(a * b for a, b in zip(x, x1)); d2 = sum(a * b for a, b in zip(x1, x2))
            c2 = d * d / (sum(a * a for a in x) * sum(a * a for a in x1))
            c22 = d2 * d2 / (sum(a * a for a in x1) * sum(a * a for a in x2))
            total += 1
            back += (c2 == c22 and (d > 0) == (d2 > 0) or (d == 0 and d2 == 0))
            cs.setdefault((na, nb), set()).add((("+" if d > 0 else "-" if d < 0 else "0"), c2))
    out.append(f"  states: {total}; second step has the same cos (same sign and size) as the first: {back}")
    for (na, nb), v in cs.items():
        out.append(f"  A = {na:22s} B = {nb:26s} sign and cos^2 over the 8 arrays: {sorted((s, str(c)) for s, c in v)}")
    text = "\n".join(out) + "\n"
    (HERE / "results" / (pathlib.Path(__file__).stem + ".txt")).write_text(text, encoding="utf-8")
    print(text)


I2 = P.mat([[1, 0], [0, 1]])
P_AS = {"identity": I2, "shear [[1,1],[0,1]]": P.mat([[1, 1], [0, 1]]), "[[2,1],[1,1]]": P.mat([[2, 1], [1, 1]]),
        "[[1,2],[3,4]]": P.mat([[1, 2], [3, 4]]), "stretch [[2,0],[0,1]]": P.mat([[2, 0], [0, 1]]),
        "rotation (3/5,4/5)": [[F(3, 5), F(-4, 5)], [F(4, 5), F(3, 5)]]}
P_BS = {"identity": I2, "rotation (3/5,4/5)": [[F(3, 5), F(-4, 5)], [F(4, 5), F(3, 5)]],
        "rotation (5/13,12/13)": [[F(5, 13), F(-12, 13)], [F(12, 13), F(5, 13)]], "reflection [[0,1],[1,0]]": P.mat([[0, 1], [1, 0]])}

if __name__ == "__main__":
    main()
