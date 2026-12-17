#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""First-order multipliers of a small perturbation of the state  T = A (x) x  for any number of blocks n
(N = 8n), where A is the n x n x n array with all cells 1 and x is an 8x8x8 content.  Exact integers.  No run.

  Tri(T) = tau(T, T, T),   tau(X, Y, Z)_ijk = sum_pqr X_ipq Y_qjr Z_rpk   (linear in each of the three).
  Jacobian:  J(T) d = tau(d, T, T) + tau(T, d, T) + tau(T, T, d).
  For product arrays tau(a1 (x) x1, a2 (x) x2, a3 (x) x3) = tau(a1, a2, a3) (x) tau(x1, x2, x3)  (the indices factor),
  so for d = a (x) xi:
      J(T) d = tau(a,A,A) (x) l1(xi) + tau(A,a,A) (x) l2(xi) + tau(A,A,a) (x) l3(xi),
      l1(xi) = tau(xi, x, x),  l2(xi) = tau(x, xi, x),  l3(xi) = tau(x, x, xi)     (512 x 512 matrices).
  With A = all ones:  tau(a,A,A)_ijk = n * sum_pq a_ipq,  tau(A,a,A)_ijk = n * sum_qr a_qjr,  tau(A,A,a)_ijk = n * sum_rp a_rpk.
  Split each index of the blocks into "constant" (c, 1 direction) and "sum zero" (z, n-1 directions).  Then
      sector (c,c,c), 1 copy:        J = n^3 (l1 + l2 + l3) = n^3 J(x)      (the 8x8x8 problem itself)
      sector (z,c,c), n-1 copies:    J = n^3 l1
      sector (c,z,c), n-1 copies:    J = n^3 l2
      sector (c,c,z), n-1 copies:    J = n^3 l3
      sectors with two or three z:   J = 0       (3 (n-1)^2 + (n-1)^3 copies)
  One period (2 steps): Tri(T) = A (x) (n^3 Tri(x)), Tri^2(T) = n^12 A (x) Tri^2(x) = 256 n^12 T, so the multiplier
  of a perturbation relative to the state is that of  P_i = l_i(Tri(x)) l_i(x) / 256  in the sectors with one z,
  independent of n.
  Changes of reading in the sectors with one z: the generator (u 1^T / n) (x) f with u of sum zero and any f in gl(8)
  gives u (x) (f acting on index 1 of x) in (z,c,c); its transpose gives u (x) (f^T on index 3) in (c,c,z); the
  antisymmetric generator of index 2 built on it gives u (x) (f on index 2 of x) in (c,z,c), for every f in gl(8).

What is computed (x = the stable period-2 array on i,k in (6,7), j in (0,1); the three pairs; all 8 arrays):
  (1) exact check of the sector formula at n = 2 (N = 16): J(T) d by tau itself for all 8 x 512 = 4096 basis
      perturbations against the formula; and the rank of all changes of reading at N = 16 against the sector count.
  (2) for i = 1, 2, 3: P_i; exact check that the changes of reading of the sector have multiplier 1; their exact rank;
      the exact number of differentials kept with multiplier 1 besides them; the multipliers in floating point.
  (3) the counts for N = 8n as formulas in n, and their values for N = 8, 16, 64, 512.
Output: results/<this name>.txt
"""
import itertools
import pathlib
import sys

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import check_count_of_freedoms_of_the_n_cubed_array_that_do_not_depend_on_the_reading_and_of_those_kept_by_tri_exact_integers_20261217 as C  # noqa: E402

MU = 256
P1, P2 = 2147483647, 2147483629


def tau(X, Y, Z):
    return np.einsum("ipq,qjr,rpk->ijk", X, Y, Z, optimize=True)


def partials(x):
    """l1, l2, l3 as 512 x 512 integer matrices (rows: cell of the result, columns: cell of the perturbation)."""
    n = x.shape[0]
    I = np.eye(n, dtype=np.int64)
    X = np.einsum("cjr,rbk->cjbk", x, x)
    Y = np.einsum("ipa,cpk->iack", x, x)
    Z = np.einsum("ibq,qja->ibja", x, x)
    l1 = np.einsum("ia,cjbk->ijkabc", I, X).reshape(n ** 3, n ** 3)
    l2 = np.einsum("jb,iack->ijkabc", I, Y).reshape(n ** 3, n ** 3)
    l3 = np.einsum("kc,ibja->ijkabc", I, Z).reshape(n ** 3, n ** 3)
    return l1, l2, l3


def sector_orbit(x, index):
    """Columns: f acting on one index of x, f = E_ab in gl(8) (64 generators)."""
    cols = []
    for a in range(8):
        for b in range(8):
            D = np.zeros_like(x)
            if index == 1:
                D[a, :, :] = x[b, :, :]
            elif index == 2:
                D[:, a, :] = x[:, b, :]
            else:
                D[:, :, a] = x[:, :, b]
            cols.append(D.reshape(-1))
    return np.array(cols, dtype=np.int64).T


def kron3(a, xi):
    """a: 2x2x2 over the blocks, xi: 8x8x8; index = 8 * block + inner."""
    return np.einsum("IJK,ijk->IiJjKk", a, xi).reshape(16, 16, 16)


def check_sector_formula_n2(x, out):
    n = 2
    A = np.ones((n, n, n), dtype=np.int64)
    T = kron3(A, x)
    l = partials(x)
    Jx = l[0] + l[1] + l[2]
    assert (Jx == C.jacobian(x)).all()
    vec = {"c": np.array([1, 1], dtype=np.int64), "z": np.array([1, -1], dtype=np.int64)}
    bad = done = 0
    for s in itertools.product("cz", repeat=3):
        a = np.einsum("I,J,K->IJK", vec[s[0]], vec[s[1]], vec[s[2]])
        nz = s.count("z")
        M = Jx if nz == 0 else (l["".join(s).index("z")] if nz == 1 else None)
        for cell in range(512):
            xi = np.zeros(512, dtype=np.int64)
            xi[cell] = 1
            d = kron3(a, xi.reshape(8, 8, 8))
            direct = tau(d, T, T) + tau(T, d, T) + tau(T, T, d)
            pred = np.zeros((16, 16, 16), dtype=np.int64) if M is None else kron3(a, (n ** 3 * M[:, cell]).reshape(8, 8, 8))
            bad += int((direct != pred).any())
            done += 1
    out.append(f"(1) sector formula at n = 2 (N = 16): {done} basis perturbations (8 sectors x 512 cells) compared with tau itself, exact integers: {done - bad} agree, {bad} differ")
    W = C.orbit_directions(T)
    r = max(C.rank_mod(W, P1), C.rank_mod(W, P2))
    return r


def study(name, x, out, exact=True):
    x1 = C.tri(x)
    assert (C.tri(x1) == MU * x).all()
    la, lb = partials(x), partials(x1)
    res = []
    for i in range(3):
        P = lb[i].astype(object) @ la[i].astype(object)
        O = sector_orbit(x, i + 1)
        ev = np.linalg.eigvals(np.array(P, dtype=float) / MU)
        mags = np.round(np.abs(ev), 6)
        hist = {}
        for m in mags:
            hist[float(m)] = hist.get(float(m), 0) + 1
        grow = int((mags > 1 + 1e-6).sum())
        one = int((np.abs(mags - 1) <= 1e-6).sum())
        van = int((mags < 1 - 1e-6).sum())
        if exact:
            assert (P @ O.astype(object) == MU * O.astype(object)).all()
            r = C.rank_exact(O)
            K = P - MU * np.eye(512, dtype=object)
            kept = 512 - C.rank_exact(np.concatenate([K, O.astype(object)], axis=1))
            rkP = max(C.rank_mod(np.array(P % P1, dtype=np.int64), P1), C.rank_mod(np.array(P % P2, dtype=np.int64), P2))
            out.append(f"  {name}, sector with index {i + 1} of sum zero: |multipliers| (value: number) "
                       + ", ".join(f"{m:g}: {c}" for m, c in sorted(hist.items()))
                       + f";  changes of reading (exact rank, multiplier exactly 1 checked): {r};  kept besides them (exact): {kept};"
                       f"  grow: {grow};  vanish: {van};  rank of P (mod two primes): {rkP}")
            res.append(dict(reading=r, kept=kept, grow=grow, one=one, vanish=van))
        else:
            out.append(f"  {name}, sector with index {i + 1} of sum zero: |multipliers| (value: number) "
                       + ", ".join(f"{m:g}: {c}" for m, c in sorted(hist.items())) + f";  grow: {grow}")
            res.append(dict(grow=grow, one=one, vanish=van))
    return res


def main():
    out = []
    rep = (1, 1, 1, -1, -1, -1, 1, -1)
    x = C.placed(8, rep, (6, 7), (0, 1))
    r16 = check_sector_formula_n2(x, out)
    out.append("")
    out.append("(2) the three sectors with one index of sum zero; P_i = l_i(Tri(x)) l_i(x), multipliers = eigenvalues of P_i / 256")
    res = study(f"array {rep} on i,k in (6,7), j in (0,1)", x, out)
    out.append("")
    out.append("  the other placements and arrays (floating-point multipliers only):")
    stable = [s for s in itertools.product((1, -1), repeat=8)
              if (lambda a: (C.tri(C.tri(a)) == MU * a).all() and not (C.tri(a) == 4 * a).all() and
                  (lambda M0, M1: (M0 @ M1 != M1 @ M0).any())(a[:, 0, :], a[:, 1, :]))(np.array(s, dtype=np.int64).reshape(2, 2, 2))]
    out.append(f"  stable period-2 arrays found by the criterion (period 2, slices do not commute): {len(stable)}")
    summary = set()
    for pair in ((2, 3), (4, 5), (6, 7)):
        for s in stable:
            tmp = []
            rr = study(f"array {s} on i,k in {pair}", C.placed(8, s, pair, (0, 1)), tmp, exact=False)
            summary.add(tuple((d["grow"], d["one"], d["vanish"]) for d in rr))
    out.append(f"  (grow, multiplier 1, vanish) for the sectors 1, 2, 3 over the {3 * len(stable)} placements and arrays: {sorted(summary)}")
    out.append("")
    # (3) counts for general n
    base = dict(reading=40, magnitude=1, kept=3, grow=0, vanish=468)       # the (c,c,c) sector = the 8x8x8 problem (result file of 2026-12-17)
    sr = sum(d["reading"] for d in res); sk = sum(d["kept"] for d in res); sg = sum(d["grow"] for d in res)
    sv1 = sum(512 - d["reading"] - d["kept"] - d["grow"] for d in res)
    out.append("(3) counts for N = 8n (cells 512 n^3); sectors with two or three indices of sum zero have multiplier 0")
    out.append(f"  changes of reading: 40 + (n-1) * {sr};   check at n = 2 against the rank of all changes of reading at N = 16 (mod two primes): {40 + sr} vs {r16}")
    out.append(f"  common magnitude: 1")
    out.append(f"  kept (multiplier exactly 1, besides the changes of reading): 3 + (n-1) * {sk}")
    out.append(f"  grow (multiplier > 1): 0 + (n-1) * {sg}")
    out.append(f"  vanish: 468 + (n-1) * {sv1} + 512 * (3 (n-1)^2 + (n-1)^3)")
    out.append("  n | N | cells | changes of reading | magnitude | kept | grow | vanish | sum")
    for n in (1, 2, 8, 64):
        rd = 40 + (n - 1) * sr; kp = 3 + (n - 1) * sk; gr = (n - 1) * sg
        vn = 468 + (n - 1) * sv1 + 512 * (3 * (n - 1) ** 2 + (n - 1) ** 3)
        out.append(f"  {n} | {8 * n} | {512 * n ** 3} | {rd} | 1 | {kp} | {gr} | {vn} | {rd + 1 + kp + gr + vn}")
        assert rd + 1 + kp + gr + vn == 512 * n ** 3
    text = "\n".join(out) + "\n"
    (HERE / "results" / (pathlib.Path(__file__).stem + ".txt")).write_text(text, encoding="utf-8")
    print(text)


if __name__ == "__main__":
    main()
