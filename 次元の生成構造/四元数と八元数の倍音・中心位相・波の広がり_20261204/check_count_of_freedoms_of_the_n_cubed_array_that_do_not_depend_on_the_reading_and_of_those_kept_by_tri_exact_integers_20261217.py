#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Exact count (no run of the engine): how many freedoms of an n x n x n array do not depend on the reading,
and how many of them are kept by Tri at the states that Tri sends back to themselves.

  Tri(T)_ijk = sum_pqr T_ipq T_qjr T_rpk      (the formula of the paper, eq. (1); not changed here)

With (M_p)_iq = T_ipq (index 1 = row, index 3 = column, index 2 = label of the matrix):
  Tri(M)_j = sum_p M_p M_j M_p.

Changes of the reading that commute with Tri (checked before on 2x2x2, 24 pairs; here checked again in the
infinitesimal form, exactly, on every state used):
  index 1 by an invertible A, index 3 by the inverse transpose of A   (M_p -> A M_p A^-1,   n^2 generators)
  index 2 by an orthogonal B                                           (labels mixed,      n(n-1)/2 generators)
The multiple of the identity in A moves nothing, so at most n^2 - 1 + n(n-1)/2 directions are moved.
The common magnitude (T -> c T) is one more direction that is not read from inside.

What is counted, for a state T (all in exact integer arithmetic):
  1. rank of the directions moved by the changes of reading at T (the tangent of the orbit) = d_orbit;
     the changes that do not move T: n^2 + n(n-1)/2 - d_orbit;
     freedoms that do not depend on the reading and on the common magnitude: n^3 - d_orbit - 1.
     A rank found at one state is a lower bound for the general state; when it reaches the upper bound
     n^2 - 1 + n(n-1)/2 the count for the general state is exact.
  2. rank of the Jacobian of Tri at T (mod a prime: a lower bound; equal to n^3 means Tri is locally invertible).
  3. if Tri^p(T) = mu T with p = 1 or 2 and mu != 0: Jtot = Jacobian of Tri^p at T.  Directions of the orbit have
     multiplier mu, the common magnitude has 3^p mu.  A quantity f that does not depend on the reading and on the
     magnitude and is kept by Tri has a differential phi at T with phi Jtot = mu phi, phi (orbit) = 0, phi (T) = 0.
     Their number is n^3 - rank [Jtot - mu I | orbit | T]  (exact).  This is the number of freedoms kept to first
     order at T, and an upper bound for the number of kept quantities with independent differentials at T.
     The multipliers of all n^3 directions (eigenvalues of Jtot / mu) are also listed; these are computed in
     floating point (numpy) and are a supplement, not part of the exact count.
  4. is Tri(T) = lambda * (signs a_i b_j a_k) T ?  (a sign change of the basis: then the "period 2" of the cells
     is a motion along the orbit, and the state is fixed when read without a basis.)
  5. the two quantities of degree 2 that do not depend on the reading, I1 = sum_p tr(M_p M_p) and
     I2 = sum_p tr(M_p)^2: is I1/I2 kept by Tri at the general states?  (the simplest candidate.)

States.  No random numbers: the "general" states are fixed integer formulas written below; they only serve to
reach the upper bound of the rank (any state that reaches it proves the count).
Output: results/<this name>.txt
"""
import itertools
import math
import pathlib
import sys
from fractions import Fraction

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "三次元正方配列の積と自己無撞着_20261127"))
from bm_product_algebra_tables_v0 import make_mult_table  # noqa: E402

P1, P2 = 2147483647, 2147483629  # two primes below 2^31


def tri(T):
    R = np.einsum("ipq,qjr,rpk->ijk", T, T, T)
    assert np.abs(R).max() < 2 ** 50
    return R


def jacobian(T):
    """J[(i,j,k),(a,b,c)] = d Tri(T)_ijk / d T_abc  (three terms, one for each factor)."""
    n = T.shape[0]
    I = np.eye(n, dtype=np.int64)
    X = np.einsum("cjr,rbk->cjbk", T, T)
    Y = np.einsum("ipa,cpk->iack", T, T)
    Z = np.einsum("ibq,qja->ibja", T, T)
    J = (np.einsum("ia,cjbk->ijkabc", I, X) + np.einsum("jb,iack->ijkabc", I, Y)
         + np.einsum("kc,ibja->ijkabc", I, Z))
    return J.reshape(n ** 3, n ** 3)


def orbit_directions(T):
    """Columns: the change of T under each generator.  n^2 for A (X T - T X), n(n-1)/2 for B (Y on index 2)."""
    n = T.shape[0]
    cols = []
    for a in range(n):
        for b in range(n):
            D = np.zeros_like(T)
            D[a, :, :] += T[b, :, :]
            D[:, :, b] -= T[:, :, a]
            cols.append(D.reshape(-1))
    for b in range(n):
        for d in range(b + 1, n):
            D = np.zeros_like(T)
            D[:, b, :] += T[:, d, :]
            D[:, d, :] -= T[:, b, :]
            cols.append(D.reshape(-1))
    return np.array(cols, dtype=np.int64).T


def rank_exact(M):
    """Rank over the rationals by integer elimination (rows divided by their gcd).  Exact."""
    A = [[int(v) for v in row] for row in np.asarray(M)]
    rows, cols = len(A), len(A[0]) if A else 0
    r = 0
    for c in range(cols):
        cand = [i for i in range(r, rows) if A[i][c] != 0]
        if not cand:
            continue
        piv = min(cand, key=lambda i: abs(A[i][c]))
        A[r], A[piv] = A[piv], A[r]
        pr = A[r]
        pc = pr[c]
        nz = [j for j in range(c, cols) if pr[j] != 0]
        for i in range(r + 1, rows):
            row = A[i]
            f = row[c]
            if f == 0:
                continue
            g0 = math.gcd(pc, f)
            mp, mf = pc // g0, f // g0
            if mp != 1:
                row = [v * mp for v in row]
            for j in nz:
                row[j] -= mf * pr[j]
            g = 0
            for v in row:
                if v:
                    g = math.gcd(g, v)
                    if g == 1:
                        break
            if g > 1:
                row = [v // g for v in row]
            A[i] = row
        r += 1
        if r == rows:
            break
    return r


def rank_mod(M, p):
    """Rank modulo a prime (never larger than the rank over the rationals)."""
    A = np.mod(np.asarray(M, dtype=np.int64), p)
    rows, cols = A.shape
    r = 0
    for c in range(cols):
        nzr = np.nonzero(A[r:, c])[0]
        if nzr.size == 0:
            continue
        piv = r + int(nzr[0])
        if piv != r:
            A[[r, piv]] = A[[piv, r]]
        inv = pow(int(A[r, c]), p - 2, p)
        A[r] = (A[r] * inv) % p
        f = A[:, c].copy()
        f[r] = 0
        idx = np.nonzero(f)[0]
        if idx.size:
            A[idx] = (A[idx] - (f[idx, None] * A[r][None, :]) % p) % p
        r += 1
        if r == rows:
            break
    return r


def sign_change_of_basis(T, R):
    """Is R = lambda * a_i b_j a_k T_ijk with signs a, b and one number lambda?  Returns (lambda, a, b) or None."""
    n = T.shape[0]
    nzT, nzR = T != 0, R != 0
    if not nzT.any() or (nzT != nzR).any():
        return None
    ratios = {Fraction(int(abs(r)), int(abs(t))) for t, r in zip(T[nzT], R[nzT])}
    if len(ratios) != 1:
        return None
    lam = next(iter(ratios))
    S = np.sign(R) * np.sign(T)  # wanted: a_i b_j a_k on the nonzero cells
    for a in itertools.product((1, -1), repeat=n - 1):
        a = np.array((1,) + a)
        Q = S * a[:, None, None] * a[None, None, :]
        b = []
        for j in range(n):
            vals = set(Q[:, j, :][nzT[:, j, :]].tolist())
            if len(vals) > 1:
                break
            b.append(vals.pop() if vals else 1)
        else:
            return lam, a.tolist(), b
    return None


def general_state(n, which):
    T = np.zeros((n, n, n), dtype=np.int64)
    for i in range(n):
        for j in range(n):
            for k in range(n):
                if which == "A":
                    v = ((i + 1) * (j + 2) * (k + 3) + (i + 2) ** 2 * (k + 1) + (j + 1) ** 3 + i * j * k * k) % 11 - 5
                else:
                    v = ((i + 3) ** 3 + (j + 1) * (k + 2) ** 2 + (i + 1) * (j + 5) + 7 * i * k + j * j * k) % 13 - 6
                T[i, j, k] = v
    return T


def placed(n, s, pair_ik, pair_j):
    T = np.zeros((n, n, n), dtype=np.int64)
    for a in range(2):
        for b in range(2):
            for c in range(2):
                T[pair_ik[a], pair_j[b], pair_ik[c]] = s[4 * a + 2 * b + c]
    return T


def invariants_degree_2(T):
    I1 = int(np.einsum("ipq,qpi->", T.astype(object), T.astype(object)))
    I2 = int(np.einsum("ipi,kpk->", T.astype(object), T.astype(object)))
    return I1, I2


def check_jacobian_and_generators(T, J, W, out_checks):
    n = T.shape[0]
    R = tri(T)
    assert (J @ T.reshape(-1) == 3 * R.reshape(-1)).all()
    D = general_state(n, "B")
    lhs = (tri(T + D) - tri(T - D)) // 2 - tri(D)
    assert ((tri(T + D) - tri(T - D)) % 2 == 0).all()
    assert (J @ D.reshape(-1) == lhs.reshape(-1)).all()
    WR = orbit_directions(R)
    assert (J @ W == WR).all()  # Tri commutes with every generator, to first order, exactly
    out_checks[0] += 3


def study(name, T, out, checks, spectrum=True):
    n = T.shape[0]
    n3 = n ** 3
    gens = n * n + n * (n - 1) // 2
    bound = n * n - 1 + n * (n - 1) // 2
    J = jacobian(T)
    W = orbit_directions(T)
    check_jacobian_and_generators(T, J, W, checks)
    d_orbit = rank_exact(W)
    d_scale = rank_exact(np.concatenate([W, T.reshape(-1, 1)], axis=1))
    rJ = max(rank_mod(J, P1), rank_mod(J, P2))
    R = tri(T)
    line = [f"{name}", f"  n = {n}, cells {n3}, nonzero cells {int((T != 0).sum())}, nonzero cells of Tri {int((R != 0).sum())}",
            f"  directions moved by the changes of reading (rank, exact): {d_orbit}   (upper bound {bound}; generators {gens};"
            f" changes that do not move the state: {gens - d_orbit})",
            f"  with the common magnitude: {d_scale}",
            f"  freedoms that do not depend on the reading and on the magnitude: {n3} - {d_scale} = {n3 - d_scale}",
            f"  rank of the Jacobian of Tri (mod two primes, lower bound): {rJ} of {n3}"
            + ("  -> Tri is locally invertible here (exact)" if rJ == n3 else "")]
    sc = sign_change_of_basis(T, R)
    if sc:
        lam, a, b = sc
        line.append(f"  Tri(T) = lambda * (a_i b_j a_k) T with signs: yes, lambda = {lam}, a = {a}, b = {b}"
                    + ("  (Tri(T) = lambda T itself)" if set(a) == {1} and set(b) == {1} else
                       "  -> a sign change of the basis: fixed when read without a basis"))
    else:
        line.append("  Tri(T) = lambda * (a_i b_j a_k) T with signs: no")
    # period up to the magnitude
    chain, cur, Jtot, mu, period = [T], T, None, None, None
    for p in (1, 2):
        Jc = jacobian(cur)
        Jtot = Jc if Jtot is None else Jc.astype(object) @ Jtot.astype(object)
        cur = tri(cur)
        nzT = T != 0
        if nzT.any() and ((cur != 0) == nzT).all():
            ratios = {Fraction(int(c), int(t)) for t, c in zip(T[nzT], cur[nzT])}
            if len(ratios) == 1:
                mu, period = next(iter(ratios)), p
                break
        if not (cur != 0).any():
            break
    if period is None:
        line.append("  Tri^p(T) = mu T for p = 1 or 2: no  (the count of kept freedoms is not defined at this state)")
    else:
        assert mu.denominator == 1
        mu = int(mu)
        line.append(f"  Tri^{period}(T) = mu T: yes, mu = {mu}")
        Jt = np.array(Jtot, dtype=object)
        assert (Jt @ W.astype(object) == mu * W.astype(object)).all()
        assert (Jt @ T.reshape(-1).astype(object) == 3 ** period * mu * T.reshape(-1).astype(object)).all()
        checks[0] += 2
        K = Jt - mu * np.eye(n3, dtype=object)
        big = np.concatenate([K, W.astype(object), T.reshape(-1, 1).astype(object)], axis=1)
        rk = rank_exact(big)
        kept = n3 - rk
        trans = n3 - d_scale
        line.append(f"  freedoms kept to first order (differentials with multiplier exactly 1, exact): {kept} of the {trans}"
                    f"   (rank [Jtot - mu I | orbit | T] = {rk})")
        if spectrum:
            ev = np.linalg.eigvals(np.array(Jt, dtype=float) / mu)
            mags = np.round(np.abs(ev), 6)
            hist = {}
            for m in mags:
                hist[float(m)] = hist.get(float(m), 0) + 1
            line.append("  |multipliers| of all directions, floating point (value: number): "
                        + ", ".join(f"{m:g}: {c}" for m, c in sorted(hist.items())))
            grow = int((mags > 1 + 1e-6).sum()) - 1
            line.append(f"    of these: the common magnitude 1 (multiplier {3 ** period}); orbit {d_orbit} (multiplier 1);"
                        f" other directions with |multiplier| > 1: {grow}; = 1: {int((np.abs(mags - 1) <= 1e-6).sum()) - d_orbit};"
                        f" < 1: {int((mags < 1 - 1e-6).sum())}")
    out.extend(line)
    out.append("")
    return d_orbit, d_scale


def main():
    out, checks = [], [0]
    out.append("Part 1. General states (fixed integer formulas A and B, no random numbers): the count for n = 2 .. 8")
    out.append("n | cells | upper bound n^2-1+n(n-1)/2 | rank at A | rank at B | exact? | not depending on the reading | and on the magnitude")
    for n in range(2, 9):
        bound = n * n - 1 + n * (n - 1) // 2
        ranks = []
        for w in "AB":
            T = general_state(n, w)
            ranks.append(rank_exact(orbit_directions(T)))
            rs = rank_exact(np.concatenate([orbit_directions(T), T.reshape(-1, 1)], axis=1))
            assert rs == ranks[-1] + 1 or ranks[-1] < bound
        best = max(ranks)
        out.append(f"{n} | {n ** 3} | {bound} | {ranks[0]} | {ranks[1]} | {'yes' if best == bound else 'lower bound only'} |"
                   f" {n ** 3 - best} | {n ** 3 - best - 1}")
    out.append("")
    out.append("Part 2. The simplest candidate: I1 = sum_p tr(M_p M_p), I2 = sum_p tr(M_p)^2 at the general states, n = 8")
    for w in "AB":
        T = general_state(8, w)
        a1, a2 = invariants_degree_2(T)
        b1, b2 = invariants_degree_2(tri(T))
        out.append(f"  state {w}: I1 = {a1}, I2 = {a2}, I1/I2 = {Fraction(a1, a2)};  after Tri: I1 = {b1}, I2 = {b2},"
                   f" I1/I2 = {Fraction(b1, b2)};  kept: {'yes' if Fraction(a1, a2) == Fraction(b1, b2) else 'no'}")
    out.append("")
    out.append("Part 3. States, one by one")
    out.append("")
    for w in "AB":
        study(f"general state {w}, 8x8x8", general_state(8, w), out, checks)
    stable2 = (1, 1, 1, -1, -1, -1, 1, -1)     # stable period 2, sum 0 (the array of the runs of 2026-12-16)
    unstable2 = (1, 1, 1, 1, -1, 1, -1, 1)     # period 2 with spectrum (9, 9, 1 x 6)
    fixed_a = (1, 1, 1, 1, 1, 1, 1, 1)         # product of three vectors, spectrum (3, 1, 1, 1, 0 x 4)
    fixed_b = (1, 1, 1, 1, 1, -1, 1, -1)       # fixed, spectrum (3, 3, 1 x 6)
    for nm, s in (("stable period-2 array", stable2), ("unstable period-2 array", unstable2),
                  ("fixed array, product of three vectors", fixed_a), ("fixed array with spectrum (3, 3, 1 x 6)", fixed_b)):
        study(f"2x2x2 itself: {nm} {s}", placed(2, s, (0, 1), (0, 1)), out, checks)
    for nm, s in (("stable period-2 array", stable2), ("unstable period-2 array", unstable2),
                  ("fixed array, product of three vectors", fixed_a)):
        study(f"8x8x8: {nm} {s} on i,k in (6,7), j in (0,1), other cells 0", placed(8, s, (6, 7), (0, 1)), out, checks)
    study("8x8x8: all cells 1", np.ones((8, 8, 8), dtype=np.int64), out, checks)
    O = np.array(make_mult_table(8), dtype=np.int64)
    study("8x8x8: multiplication table of the octonions, T[a][b][c] with e_a e_b = sum_c T[a][b][c] e_c", O, out, checks)
    study("8x8x8: the same table with index 2 and index 3 exchanged (M_b = left multiplication by e_b ... as T[a][c][b])",
          np.transpose(O, (0, 2, 1)).copy(), out, checks)
    Q = np.zeros((8, 8, 8), dtype=np.int64)
    Q[:4, :4, :4] = np.array(make_mult_table(4), dtype=np.int64)
    study("8x8x8: multiplication table of the quaternions on indices 0..3, other cells 0", Q, out, checks)
    out.append(f"exact checks passed (Jacobian against Tri, Jacobian against the cubic identity, generators commute with Tri,"
               f" multipliers of the orbit and of the magnitude): {checks[0]}")
    text = "\n".join(out) + "\n"
    (HERE / "results" / (pathlib.Path(__file__).stem + ".txt")).write_text(text, encoding="utf-8")
    print(text)


if __name__ == "__main__":
    main()
