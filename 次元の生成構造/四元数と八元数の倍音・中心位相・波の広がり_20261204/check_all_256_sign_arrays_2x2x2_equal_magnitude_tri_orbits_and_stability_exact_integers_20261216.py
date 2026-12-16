#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Exhaustive exact-integer check (no run of the engine): all 256 arrays of size 2x2x2 whose 8 cells are +1 or -1
(every cell has the same magnitude; only the signs differ), under  Tri(T)_ijk = sum_pqr T_ipq T_qjr T_rpk.

For each array B:
  - Tri(B): is it  lambda * (a +-1 array) ?  (do all cells keep the same magnitude ?)  or zero ?  or unequal ?
  - the orbit B -> Tri(B)/lambda -> ... while the magnitudes stay equal: fixed (period 1), period p, or leaves.
  - for the arrays on a periodic orbit: the Jacobian of Tri over one period, divided by the product of the lambdas.
    Its eigenvalues: 3^p is the direction of the state itself (Tri is cubic);  |other eigenvalues| <= 1 means that a
    small disturbance does not grow relative to the state;  > 1 means that it grows.
Output: results/<this name>.txt
"""
import itertools
import pathlib

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
IDX = list(itertools.product(range(2), repeat=3))


def tri(T):
    return np.einsum("ipq,qjr,rpk->ijk", T, T, T)


def jac(T):
    """d Tri(T)[ijk] / d T[abc], exact integers, as an 8x8 matrix."""
    J = np.zeros((8, 8), dtype=np.int64)
    for m, (a, b, c) in enumerate(IDX):
        D = np.zeros((2, 2, 2), dtype=np.int64)
        D[a, b, c] = 1
        d = (np.einsum("ipq,qjr,rpk->ijk", D, T, T) + np.einsum("ipq,qjr,rpk->ijk", T, D, T) + np.einsum("ipq,qjr,rpk->ijk", T, T, D))
        J[:, m] = d.ravel()
    return J


def classify(B):
    R = tri(B)
    mags = set(abs(int(v)) for v in R.ravel())
    if mags == {0}:
        return "zero", 0, None
    if len(mags) == 1:
        lam = mags.pop()
        return "equal", lam, R // lam
    return "unequal", None, R


def main():
    out = []
    counts = {"zero": 0, "equal": 0, "unequal": 0}
    arrays = [np.array(s, dtype=np.int64).reshape(2, 2, 2) for s in itertools.product((1, -1), repeat=8)]
    key = lambda A: tuple(int(v) for v in A.ravel())
    info = {}
    for B in arrays:
        kind, lam, nxt = classify(B)
        counts[kind] += 1
        info[key(B)] = (kind, lam, nxt)
    out.append(f"Tri of the 256 sign arrays: zero {counts['zero']}, all cells of equal magnitude again {counts['equal']}, unequal magnitudes {counts['unequal']}")
    lams = sorted({lam for kind, lam, _ in info.values() if kind == "equal"})
    out.append(f"values of |lambda| when the magnitudes stay equal: {lams}")
    unequal_patterns = {}
    for kind, lam, R in info.values():
        if kind == "unequal":
            pat = tuple(sorted(abs(int(v)) for v in R.ravel()))
            unequal_patterns[pat] = unequal_patterns.get(pat, 0) + 1
    out.append(f"sorted |cells| of Tri when unequal (pattern: number of arrays): {unequal_patterns}")
    # orbits
    periodic = {}
    for B in arrays:
        seen = [key(B)]
        cur = B
        while True:
            kind, lam, nxt = info[key(cur)]
            if kind != "equal":
                break
            if key(nxt) in seen:
                if key(nxt) == seen[0]:
                    periodic[key(B)] = len(seen)
                break
            seen.append(key(nxt))
            cur = nxt
    by_period = {}
    for k, p in periodic.items():
        by_period[p] = by_period.get(p, 0) + 1
    out.append(f"arrays on a periodic orbit (period: number of arrays): {dict(sorted(by_period.items()))}; total {len(periodic)}")
    # stability over one period
    spectra = {}
    details = {}
    for k, p in periodic.items():
        cur = np.array(k, dtype=np.int64).reshape(2, 2, 2)
        M = np.eye(8)
        lamprod = 1.0
        signprod = 1
        for _ in range(p):
            kind, lam, nxt = info[key(cur)]
            M = jac(cur).astype(float) @ M
            lamprod *= lam
            cur = nxt
        Mn = M / lamprod
        ev = sorted((abs(x) for x in np.linalg.eigvals(Mn)), reverse=True)
        spec = tuple(round(float(x), 6) for x in ev)
        spectra.setdefault((p, spec), []).append(k)
        details.setdefault((p, spec), (k, Mn))
    out.append("|eigenvalues| of the Jacobian over one period, divided by the product of the lambdas (period, spectrum): number of arrays, one example")
    for (p, spec), ks in sorted(spectra.items()):
        ex = np.array(ks[0]).reshape(2, 2, 2)
        out.append(f"  period {p}: {spec}: {len(ks)} arrays; example cells (ijk order 000,001,010,011,100,101,110,111) = {ks[0]}  sum = {int(ex.sum())}")
    out.append("For one example of each class: the eigenvalues themselves, and the largest cell of (Jacobian/lambda)^n with the")
    out.append("direction of the state removed (a value that stays bounded means: no growth; growth in n means: slow, non-exponential growth)")
    for (p, spec), (k, Mn) in sorted(details.items()):
        v = np.array(k, dtype=float)
        v /= np.linalg.norm(v)
        P = np.eye(8) - np.outer(v, v)
        evs = np.linalg.eigvals(Mn)
        evtxt = "  ".join(f"{x.real:+.3f}{x.imag:+.3f}i" for x in sorted(evs, key=lambda z: (-abs(z), z.real, z.imag)))
        growth = []
        for n in (1, 10, 100, 1000):
            Q = np.linalg.matrix_power(P @ Mn @ P, n)
            growth.append(f"n={n}: {np.max(np.abs(Q)):.3e}")
        out.append(f"  period {p} {spec}: eigenvalues {evtxt}")
        out.append(f"      " + "   ".join(growth))
    text = "\n".join(out) + "\n"
    (HERE / "results" / (pathlib.Path(__file__).stem + ".txt")).write_text(text, encoding="utf-8")
    print(text)


if __name__ == "__main__":
    main()
