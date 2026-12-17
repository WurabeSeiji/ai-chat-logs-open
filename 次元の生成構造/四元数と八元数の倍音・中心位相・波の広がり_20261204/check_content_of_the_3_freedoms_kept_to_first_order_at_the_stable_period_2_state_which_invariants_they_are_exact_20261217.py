#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""What are the 3 freedoms kept to first order at the stable period-2 state (8x8x8, array on 8 cells)?  Exact.  No run.

The count program of 2026-12-17 found: of the 471 directions that do not depend on the reading or on the magnitude,
3 differentials have multiplier exactly 1 over one period (Tri^2 T = 256 T).  A "kept differential" is a linear
form phi on the 512 cells with
    phi (J2 - 256 I) = 0,   phi (changes of reading) = 0,   phi (T) = 0,          J2 = Jacobian of Tri^2 at T.
Here the candidates are the differentials of quantities that do not depend on the reading (M_p = slice of index 2):
    I1 = sum_p tr(M_p M_p)                      I2 = sum_p (tr M_p)^2
    Qa = sum_pq (tr M_p M_q)^2                  Qb = sum_pq tr(M_p) tr(M_q) tr(M_p M_q)
    Qc = sum_pq tr(M_p M_p M_q M_q)             Qd = sum_pq tr(M_p M_q M_p M_q)
(degree 2 and 4; an odd degree is not possible because the labels p must be contracted in pairs).
Gradients are exact: for a polynomial g of degree <= 4,  g'(0) = [8 (g(1) - g(-1)) - (g(2) - g(-2))] / 12.
A quantity F of degree d has dF(T) = d F(T); so dF itself is used when F(T) = 0, and for the quartics the
combinations F(T)-free:  Qy(T) dQx - Qx(T) dQy  (the differential of the ratio, up to a factor).
The gradients of I2 and Qb vanish at the state (they are quadratic in the traces of the slices, which are 0 there),
so the traces themselves are added as candidates:  tr M_0 and tr M_1 (linear forms; under a rotation of the labels
they turn into each other, and at a state where both are 0 their first-order change under a rotation is 0),
once as the trace over the pair i in (6,7) and once as the trace over all 8 values of the index.
For a pair of 2x2 matrices the quantities that do not depend on the reading are functions of the vector
v = (tr M_0, tr M_1) and the symmetric matrix S_pq = tr(M_p M_q):  I2 = |v|^2, I1 = tr S, Qa = tr S^2, Qb = v S v.
For each candidate: is it 0 on the changes of reading and on T, and is phi J2 = 256 phi (exact integers).
Then the exact rank of the kept candidates, and all combinations of the candidates that are kept (exact null space).
Output: results/<this name>.txt
"""
import itertools
import pathlib
import sys
from fractions import Fraction

import numpy as np
import sympy

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import check_count_of_freedoms_of_the_n_cubed_array_that_do_not_depend_on_the_reading_and_of_those_kept_by_tri_exact_integers_20261217 as C  # noqa: E402

MU = 256
INV = {
    "I1": lambda T: int(np.einsum("ipq,qpi->", T, T)),
    "I2": lambda T: int((np.einsum("ipi->p", T) ** 2).sum()),
    "Qa": lambda T: int((np.einsum("ipq,qri->pr", T, T) ** 2).sum()),
    "Qb": lambda T: int(np.einsum("p,r,pr->", np.einsum("ipi->p", T), np.einsum("ipi->p", T), np.einsum("ipq,qri->pr", T, T))),
    "Qc": lambda T: int(np.einsum("ipa,apb,brc,cri->", T, T, T, T, optimize=True)),
    "Qd": lambda T: int(np.einsum("ipa,arb,bpc,cri->", T, T, T, T, optimize=True)),
}
DEG = {"I1": 2, "I2": 2, "Qa": 4, "Qb": 4, "Qc": 4, "Qd": 4}


def gradient(F, T):
    g = np.zeros(T.size, dtype=object)
    flat = T.reshape(-1)
    for c in range(T.size):
        vals = {}
        for e in (1, -1, 2, -2):
            flat[c] += e
            vals[e] = F(T)
            flat[c] -= e
        num = 8 * (vals[1] - vals[-1]) - (vals[2] - vals[-2])
        assert num % 12 == 0
        g[c] = num // 12
    return g


def main():
    out = []
    s = (1, 1, 1, -1, -1, -1, 1, -1)
    T = C.placed(8, s, (6, 7), (0, 1))
    T1 = C.tri(T)
    assert (C.tri(T1) == MU * T).all()
    J2 = C.jacobian(T1).astype(object) @ C.jacobian(T).astype(object)
    W = C.orbit_directions(T).astype(object)
    t = T.reshape(-1).astype(object)
    K = J2 - MU * np.eye(512, dtype=object)
    out.append(f"state: stable period-2 array {s} on i,k in (6,7), j in (0,1) of 8x8x8; Tri^2 T = {MU} T")
    val = {k: F(T) for k, F in INV.items()}
    out.append("values at the state: " + ", ".join(f"{k} = {v}" for k, v in val.items()))
    grad = {k: gradient(F, T.copy()) for k, F in INV.items()}
    for k in INV:
        assert int(grad[k] @ t) == DEG[k] * val[k]          # Euler: dF(T) = deg * F(T)
    cand = {}
    for k in INV:
        if val[k] == 0:
            cand[f"d{k}"] = grad[k]
    quart = [k for k in INV if DEG[k] == 4 and val[k] != 0]
    for a, b in itertools.combinations(quart, 2):
        cand[f"{val[b]} d{a} - {val[a]} d{b}"] = val[b] * grad[a] - val[a] * grad[b]
    for p_ in (0, 1):
        for label, rng in (("over the pair (6,7)", (6, 7)), ("over all 8 values", range(8))):
            phi = np.zeros(512, dtype=object)
            for i in rng:
                phi[np.ravel_multi_index((i, p_, i), T.shape)] = 1
            cand[f"tr M_{p_} {label}"] = phi
    for p_ in (2, 7):
        phi = np.zeros(512, dtype=object)
        for i in range(8):
            phi[np.ravel_multi_index((i, p_, i), T.shape)] = 1
        cand[f"tr M_{p_} over all 8 values"] = phi
    out.append(f"at the state: tr M_0 = {int(np.trace(T[:, 0, :]))}, tr M_1 = {int(np.trace(T[:, 1, :]))}, S = [[tr M0 M0, tr M0 M1], [tr M1 M0, tr M1 M1]] = {np.einsum('ipq,qri->pr', T, T)[:2, :2].tolist()}")
    support = {tuple(int(v) for v in np.argwhere(T != 0)[n]) for n in range(8)}
    out.append("")
    out.append("candidate | 0 on the changes of reading | 0 on T | phi J2 = 256 phi | not 0 | cells where it is not 0 (inside the 8 cells of the state?)")
    kept = {}
    for name, phi in cand.items():
        on_orbit = bool((phi @ W == 0).all())
        on_T = int(phi @ t) == 0
        eig = bool((phi @ K == 0).all())
        nz = [tuple(int(v) for v in np.unravel_index(c, T.shape)) for c in range(512) if phi[c] != 0]
        inside = all(c in support for c in nz)
        out.append(f"  {name} | {on_orbit} | {on_T} | {eig} | {len(nz) > 0} | {len(nz)} cells, inside: {inside}")
        if on_orbit and on_T and eig and nz:
            kept[name] = phi
    out.append("")
    if kept:
        Mk = sympy.Matrix([[int(v) for v in phi] for phi in kept.values()])
        out.append(f"kept candidates: {list(kept)};  exact rank: {Mk.rank()}")
    # every combination of the gradients that is a kept differential
    names = list(INV)
    G = sympy.Matrix([[int(v) for v in grad[k]] for k in names])
    cond = G * sympy.Matrix(K.tolist())
    cond = cond.row_join(G * sympy.Matrix(t.reshape(-1, 1).tolist()))
    ns = cond.T.nullspace()
    out.append(f"combinations sum c_k dF_k of the six gradients that are kept differentials (exact null space): dimension {len(ns)}")
    combos = []
    for v in ns:
        den = sympy.ilcm(*[sympy.Rational(x).q for x in v])
        c = [int(x * den) for x in v]
        phi = sum(ci * grad[k] for ci, k in zip(c, names))
        assert (phi @ K == 0).all() and (phi @ W == 0).all() and int(phi @ t) == 0
        combos.append(phi)
        out.append("   " + " + ".join(f"({ci}) d{k}" for ci, k in zip(c, names) if ci))
    rk = sympy.Matrix([[int(v) for v in phi] for phi in combos]).rank() if combos else 0
    out.append(f"   exact rank of these differentials as linear forms on the 512 cells: {rk}   (the count program found 3 kept differentials)")
    out.append("")
    out.append("the kept differentials on the 8 cells of the state (cells in order ijk = 000..111 of the 2x2x2 array; 0 elsewhere: checked above)")
    order = [(6 + a, b, 6 + c) for a in range(2) for b in range(2) for c in range(2)]
    for name, phi in kept.items():
        out.append(f"   {name}: {[int(phi[np.ravel_multi_index(c, T.shape)]) for c in order]}")
    for n, phi in enumerate(combos):
        out.append(f"   combination {n + 1}: {[int(phi[np.ravel_multi_index(c, T.shape)]) for c in order]}")
    text = "\n".join(out) + "\n"
    (HERE / "results" / (pathlib.Path(__file__).stem + ".txt")).write_text(text, encoding="utf-8")
    print(text)


if __name__ == "__main__":
    main()
