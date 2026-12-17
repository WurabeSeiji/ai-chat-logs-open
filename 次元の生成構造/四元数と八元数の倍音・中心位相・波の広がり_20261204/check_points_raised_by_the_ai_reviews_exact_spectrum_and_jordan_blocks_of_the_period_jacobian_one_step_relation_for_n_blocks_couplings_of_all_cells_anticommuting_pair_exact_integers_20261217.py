#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Checks of the points raised by the AI reviews (XSci, 2026-12-17) of the paper "an initial value usable as a
base point" (2026-12-17).  Exact integers only.  No run, no floating point, no random numbers.

State: the stable period-2 sign array s = (1,1,1,-1,-1,-1,1,-1) on the cells i,k in (6,7), j in (0,1) of every
8x8x8 block of an N x N x N array, N = 8n  (T = A (x) x, A = all ones n x n x n, x = the 8x8x8 content).

(A) One step for n blocks per index.  Tri(T)_ijk = 4 n^3 (a_i a_k) T_ijk with a = (1,...,1) (x) a_inner; the number
    of entries -1 of a is n (one in every block).  Checked directly for n = 1, 2, 3, 4, 8 (N = 8 ... 64) with the
    sandwich form Tri(M)_j = sum_p M_p M_j M_p, and for all 8 stable arrays and the 3 placements at n = 1, 2.
(B) Exact spectrum of the Jacobian J2 of Tri^2 at x (512 x 512 integers, Tri^2 x = 256 x) and Jordan blocks.
    Exact ranks of J2^k, (J2 - 256 I)^k and (J2 - 2304 I)^k give the dimensions of the generalized eigenspaces
    of the eigenvalues 0, 256 (multiplier 1) and 2304 (multiplier 9, the common magnitude).  If the three
    dimensions add up to 512 there is no other eigenvalue: the number of growing directions is exactly 0.
    rank(J2 - 256 I) = rank((J2 - 256 I)^2) means that there is no Jordan block at multiplier 1.
    The same for the three sector matrices P_i = l_i(Tri x) l_i(x) (one block index of sum zero).
(C) Couplings (entries of the Jacobian of one Tri step) seen from EVERY cell, not only from a nonzero cell.
    J_N[(I i, J j, K k), (A a, B b, C c)] = n [ d_IA l1 + d_JB l2 + d_KC l3 ]  (capital: block, small: inner),
    which follows from tau being linear in each argument and A being all ones.  The classes of the cells by
    their couplings are counted from l1, l2, l3 for any n, and compared with the Jacobian built directly at
    N = 8 and N = 16.  Rows (how the new value of a cell depends on the others) and columns (how the others
    depend on it) are both counted.  The self coupling is listed separately.
(D) The identity behind the period 2.  For each of the 8 stable arrays: (M0 + M1)^2 and (M0 - M1)^2 are multiples
    of the identity of opposite sign and M0 + M1 anticommutes with M0 - M1.  For slices c E_p with E_p^2 = e_p I
    that anticommute pairwise, sum_p M_p M_j M_p = c^2 (e_j - sum_{p != j} e_p) M_j  (two lines of algebra); the
    script checks the integer form  sum over P in {S, D} of P Q P = +-8 Q  for S = M0 + M1, D = M0 - M1.
    Also: the orbit of one stable array under the changes of reading that keep the values +-1 (signs of the basis,
    exchange of the two basis vectors, signs and exchange of the labels).
(E) The 3 kept linear forms at N = 16.  The forms (sum over all block triples) (x) phi, phi = one of the 3 kept
    forms of 8x8x8, are checked: 0 on the changes of reading, 0 on T, Phi J2 = (4 n^3)^4 Phi.  The trace of a
    full N x N slice (sum over I = K only) is checked in the same way.

Output: results/<this name>.txt
"""
import itertools
import pathlib
import sys

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import check_count_of_freedoms_of_the_n_cubed_array_that_do_not_depend_on_the_reading_and_of_those_kept_by_tri_exact_integers_20261217 as C  # noqa: E402
import check_first_order_multipliers_of_the_state_all_ones_times_8x8x8_content_for_any_number_of_blocks_by_sectors_exact_integers_20261217 as S  # noqa: E402

S_EXAMPLE = (1, 1, 1, -1, -1, -1, 1, -1)
PAIRS = ((2, 3), (4, 5), (6, 7))


def all_blocks(n, x):
    return np.kron(np.ones((n, n, n), dtype=np.int64), x)


def tri_sandwich(T):
    """Tri(M)_j = sum_p M_p M_j M_p with Python integers on the nonzero slices only."""
    N = T.shape[0]
    nzs = [p for p in range(N) if T[:, p, :].any()]
    R = np.zeros(T.shape, dtype=object)
    M = {p: T[:, p, :].astype(object) for p in nzs}
    for j in nzs:
        acc = np.zeros((N, N), dtype=object)
        for p in nzs:
            acc = acc + M[p] @ M[j] @ M[p]
        R[:, j, :] = acc
    return R


def stable_arrays():
    """The 8 stable period-2 arrays: period 2 with the two slices not commuting (criterion of the paper)."""
    res = []
    for s in itertools.product((1, -1), repeat=8):
        x = np.array(s, dtype=np.int64).reshape(2, 2, 2)
        t1 = C.tri(x)
        if not t1.any() or len(set(np.abs(t1).reshape(-1).tolist())) != 1:
            continue
        m = int(np.abs(t1).max())
        if (t1 == m * x).all():
            continue
        t2 = C.tri(t1)
        if not (t2 == int(np.abs(t2).max()) * x).all():
            continue
        M0, M1 = x[:, 0, :], x[:, 1, :]
        if (M0 @ M1 == M1 @ M0).all():
            continue
        res.append(s)
    return res


def part_a(out, stables):
    out.append("(A) one step at the state with n blocks per index (N = 8n), exact integers")
    out.append("  n | N | nonzero cells | Tri(T) = f (a_i a_k) T ? | f | 4 n^3 | entries -1 of a | Tri^2(T) = f^4 T ?")
    for n in (1, 2, 3, 4, 8):
        x = C.placed(8, S_EXAMPLE, (6, 7), (0, 1))
        T = all_blocks(n, x)
        R = tri_sandwich(T)
        if n == 1:
            assert (R == C.tri(T)).all()
        nz = np.argwhere(T != 0)
        i0, j0, k0 = nz[0]
        f = abs(int(R[i0, j0, k0]))
        a_inner = np.ones(8, dtype=np.int64)
        # the sign pattern: read a from the result on the cells of the first block
        ratio = {}
        for i, j, k in nz:
            ratio[(int(i), int(k))] = int(R[i, j, k]) // (f * int(T[i, j, k]))
        # a_i a_k = ratio; fix a on the pair (6,7) of the first block: a_6 = 1
        a_inner[7] = ratio[(6, 7)]
        assert ratio[(6, 6)] == 1 and ratio[(7, 7)] == 1 and ratio[(7, 6)] == a_inner[7]
        a = np.tile(a_inner, n)
        pred = f * a[:, None, None] * a[None, None, :] * T.astype(object)
        ok1 = bool((R == pred).all())
        R2 = tri_sandwich(np.array(R, dtype=object))
        ok2 = bool((R2 == (f ** 4) * T.astype(object)).all())
        out.append(f"  {n} | {8 * n} | {int((T != 0).sum())} | {ok1} | {f} | {4 * n ** 3} | {int((a == -1).sum())} | {ok2}")
        assert ok1 and ok2 and f == 4 * n ** 3 and int((a == -1).sum()) == n
    bad = tot = 0
    for n in (1, 2):
        for s in stables:
            for pr in PAIRS:
                T = all_blocks(n, C.placed(8, s, pr, (0, 1)))
                R = tri_sandwich(T)
                f = 4 * n ** 3
                a_in = np.ones(8, dtype=np.int64)
                a_in[pr[1]] = -1
                a = np.tile(a_in, n)
                tot += 1
                bad += int(not (R == f * a[:, None, None] * a[None, None, :] * T.astype(object)).all())
    out.append(f"  all 8 stable arrays x 3 placements at n = 1 and n = 2, with a = -1 on the second index of the pair in every block: {tot - bad} of {tot} agree")
    assert bad == 0
    out.append("  at magnitude m the factor is 4 n^3 m^2 (Tri is homogeneous of degree 3).")
    out.append("")


def gen_dims(Mat, shift, label, out, kmax=6):
    """Exact dimensions 512 - rank((Mat - shift I)^k), k = 1, 2, ... until they stop changing."""
    n = Mat.shape[0]
    K = Mat - shift * np.eye(n, dtype=object)
    P = K.copy()
    dims = []
    for k in range(1, kmax + 1):
        dims.append(n - C.rank_exact(P))
        if len(dims) >= 2 and dims[-1] == dims[-2]:
            break
        P = P @ K
    assert len(dims) >= 2 and dims[-1] == dims[-2], "did not stabilize"
    out.append(f"    {label}: dimension of the kernel of (M - {shift} I)^k, k = 1.. : {dims}")
    return dims


def part_b(out):
    out.append("(B) exact spectrum of the Jacobian of one period (Tri^2) and Jordan blocks; exact ranks over the rationals")
    x = C.placed(8, S_EXAMPLE, (6, 7), (0, 1))
    x1 = C.tri(x)
    assert (C.tri(x1) == 256 * x).all()
    J2 = C.jacobian(x1).astype(object) @ C.jacobian(x).astype(object)
    out.append("  J2 = Jacobian of Tri^2 at the 8x8x8 state (512 x 512), multiplier = eigenvalue / 256")
    d0 = gen_dims(J2, 0, "eigenvalue 0 (multiplier 0)", out)
    d1 = gen_dims(J2, 256, "eigenvalue 256 (multiplier 1)", out)
    d9 = gen_dims(J2, 2304, "eigenvalue 2304 (multiplier 9, common magnitude)", out)
    total = d0[-1] + d1[-1] + d9[-1]
    W = C.orbit_directions(x).astype(object)
    r_orbit = C.rank_exact(W)
    out.append(f"    generalized eigenspaces: {d0[-1]} + {d1[-1]} + {d9[-1]} = {total} of 512  ->  "
               + ("no other eigenvalue: growing directions besides the common magnitude are exactly 0" if total == 512 else "OTHER EIGENVALUES EXIST"))
    out.append(f"    Jordan block at multiplier 1: {'none (kernel of (J2-256)^2 equals kernel of J2-256)' if d1[0] == d1[-1] else 'PRESENT'}")
    out.append(f"    Jordan blocks at multiplier 0: kernel grows {d0} (a block of size k vanishes after k periods)")
    out.append(f"    changes of reading (exact rank): {r_orbit};  multiplier 1 besides them: {d1[-1] - r_orbit};  multiplier 0: {d0[-1]}")
    assert total == 512 and d1[0] == d1[-1] and d9[-1] == 1 and r_orbit == 40 and d1[-1] - r_orbit == 3 and d0[-1] == 468
    la, lb = S.partials(x), S.partials(x1)
    out.append("  the three sector matrices P_i = l_i(Tri x) l_i(x) (512 x 512)")
    for i in range(3):
        P = lb[i].astype(object) @ la[i].astype(object)
        e0 = gen_dims(P, 0, f"sector {i + 1}, eigenvalue 0", out)
        e1 = gen_dims(P, 256, f"sector {i + 1}, eigenvalue 256", out)
        out.append(f"    sector {i + 1}: {e0[-1]} + {e1[-1]} = {e0[-1] + e1[-1]} of 512;  Jordan block at multiplier 1: {'none' if e1[0] == e1[-1] else 'PRESENT'};"
                   f"  one-step matrix l_{i + 1}(x): rank {C.rank_exact(la[i])}, l^2 = 0: {bool((la[i].astype(object) @ la[i].astype(object) == 0).all())}")
        assert e0[-1] + e1[-1] == 512 and e1[0] == e1[-1] and e0[-1] == 496 and e1[-1] == 16
    out.append("")


def classes_from_partials(l, n, x, transpose):
    """Classes of the 512 inner cells by their couplings for n blocks per index, from l1, l2, l3 only.

    value of the coupling to the cell (A a, B b, C c) = n * sum of l_t over the t with equal block index.
    Returns {inner cell: (self coupling, {(|value|, shared indices): count})}.
    """
    L = [m.T if transpose else m for m in l]
    res = {}
    for row in range(512):
        i, j, k = np.unravel_index(row, (8, 8, 8))
        hist = {}
        selfc = 0
        for e in itertools.product((0, 1), repeat=3):
            mult = 1
            for t in range(3):
                mult *= 1 if e[t] else (n - 1)
            if mult == 0:
                continue
            v = n * (e[0] * L[0][row] + e[1] * L[1][row] + e[2] * L[2][row])
            for col in np.nonzero(v)[0]:
                a, b, c = np.unravel_index(col, (8, 8, 8))
                shared = int(e[0] and a == i) + int(e[1] and b == j) + int(e[2] and c == k)
                if shared == 3:
                    selfc = int(v[col])
                    continue
                key = (abs(int(v[col])), shared)
                hist[key] = hist.get(key, 0) + mult
        res[row] = (selfc, hist)
    return res


def classes_direct(J, N, transpose):
    Jm = J.T if transpose else J
    res = {}
    for row in range(N ** 3):
        i, j, k = np.unravel_index(row, (N, N, N))
        hist = {}
        selfc = 0
        for col in np.nonzero(Jm[row])[0]:
            a, b, c = np.unravel_index(col, (N, N, N))
            shared = int(a == i) + int(b == j) + int(c == k)
            if shared == 3:
                selfc = int(Jm[row, col])
                continue
            key = (abs(int(Jm[row, col])), shared)
            hist[key] = hist.get(key, 0) + 1
        res[row] = (selfc, hist)
    return res


def summarize(res, x, n, out, label):
    groups = {}
    for row, (selfc, hist) in res.items():
        nonzero_cell = bool(x.reshape(-1)[row] != 0)
        key = (nonzero_cell, selfc, tuple(sorted(hist.items())))
        groups[key] = groups.get(key, 0) + 1
    out.append(f"  {label}, n = {n}: classes of the 512 cells of one block (cells of all blocks are alike)")
    for (nzc, selfc, hist), cnt in sorted(groups.items(), key=lambda kv: (-kv[0][0], -sum(c for _, c in kv[0][2]))):
        others = sum(c for _, c in hist)
        mags = sorted({m for (m, _), _ in hist})
        by_shared = {sh: sum(c for (m, s2), c in hist if s2 == sh) for sh in (0, 1, 2)}
        by_mag = {m: sum(c for (m2, _), c in hist if m2 == m) for m in mags}
        out.append(f"    {cnt} cells ({'nonzero' if nzc else 'zero'} in the state): self coupling {selfc}; couplings to other cells: {others}"
                   f" (magnitudes {by_mag}; by number of shared indices 0/1/2: {by_shared[0]}/{by_shared[1]}/{by_shared[2]})")
    return groups


def part_c(out):
    out.append("(C) couplings (Jacobian of one Tri step) seen from every cell; exact integers")
    x = C.placed(8, S_EXAMPLE, (6, 7), (0, 1))
    l = S.partials(x)
    for transpose, label in ((False, "rows: dependence of the new value of the cell on the others"),
                             (True, "columns: dependence of the new values of the others on the cell")):
        pred = {n: classes_from_partials(l, n, x, transpose) for n in (1, 2, 8, 64)}
        for n in (1, 2):
            T = all_blocks(n, x)
            J = C.jacobian(T)
            direct = classes_direct(J, 8 * n, transpose)
            bad = 0
            for row in range((8 * n) ** 3):
                idx = np.unravel_index(row, (8 * n,) * 3)
                inner = int(np.ravel_multi_index(tuple(v % 8 for v in idx), (8, 8, 8)))
                bad += int(direct[row] != pred[n][inner])
            out.append(f"  {label}: formula from l1, l2, l3 against the Jacobian built directly at N = {8 * n}: {(8 * n) ** 3 - bad} of {(8 * n) ** 3} cells agree")
            assert bad == 0
        for n in (1, 2, 8, 64):
            g = summarize(pred[n], x, n, out, label)
            assert sum(cnt for (nzc, _, _), cnt in g.items() if nzc) == 8
            for (nzc, selfc, hist), cnt in g.items():
                if nzc:
                    others = sum(c for _, c in hist)
                    assert abs(selfc) == 2 * n and others + 1 == 6 * n * n - n, (n, cnt, selfc, others)
                    assert sum(c for (m, _), c in hist if m == 4 * n) == n
    out.append("  for a nonzero cell: self coupling +2n or -2n (4 cells each), and 6 n^2 - n - 1 other cells (6 n^2 - n counting the cell itself), n of them at 4n: asserted for n = 1, 2, 8, 64")
    out.append("")


def part_d(out, stables):
    out.append("(D) the identity behind the period 2: an anticommuting pair")
    I2 = np.eye(2, dtype=np.int64)
    for s in stables:
        x = np.array(s, dtype=np.int64).reshape(2, 2, 2)
        M0, M1 = x[:, 0, :], x[:, 1, :]
        Sm, Dm = M0 + M1, M0 - M1
        s2, d2 = Sm @ Sm, Dm @ Dm
        assert (s2 == s2[0, 0] * I2).all() and (d2 == d2[0, 0] * I2).all()
        anti = bool((Sm @ Dm + Dm @ Sm == 0).all())
        triS = Sm @ Sm @ Sm + Dm @ Sm @ Dm
        triD = Sm @ Dm @ Sm + Dm @ Dm @ Dm
        fS = int(triS[np.nonzero(Sm)][0] // Sm[np.nonzero(Sm)][0])
        fD = int(triD[np.nonzero(Dm)][0] // Dm[np.nonzero(Dm)][0])
        assert (triS == fS * Sm).all() and (triD == fD * Dm).all()
        t1 = C.tri(x)
        # Tri in the labels S, D: Tri(M)_S = (1/2)(S S S + D S D), Tri(M)_D = (1/2)(S D S + D D D)
        assert ((t1[:, 0, :] + t1[:, 1, :]) * 2 == triS).all() and ((t1[:, 0, :] - t1[:, 1, :]) * 2 == triD).all()
        out.append(f"  {s}: (M0+M1)^2 = {int(s2[0, 0])} I, (M0-M1)^2 = {int(d2[0, 0])} I, anticommute: {anti};"
                   f"  S S S + D S D = {fS} S,  S D S + D D D = {fD} D  ->  Tri(M)_S = {fS // 2} S, Tri(M)_D = {fD // 2} D")
        assert anti and s2[0, 0] * d2[0, 0] < 0 and {fS // 2, fD // 2} == {4, -4}
    # orbit under the changes of reading that keep the values +-1
    def moves(x):
        res = []
        for a in itertools.product((1, -1), repeat=2):
            a = np.array(a)
            res.append(a[:, None, None] * a[None, None, :] * x)        # X = diag(a)
        res.append(x[::-1, :, ::-1])                                    # X = exchange of the two basis vectors
        for b in itertools.product((1, -1), repeat=2):
            res.append(np.array(b)[None, :, None] * x)                  # Y = diag(b)
        res.append(x[:, ::-1, :])                                       # Y = exchange of the labels
        return res
    start = np.array(stables[0], dtype=np.int64).reshape(2, 2, 2)
    seen = {tuple(start.reshape(-1).tolist())}
    todo = [start]
    while todo:
        y = todo.pop()
        for z in moves(y):
            key = tuple(z.reshape(-1).tolist())
            if key not in seen:
                seen.add(key)
                todo.append(z)
    out.append(f"  orbit of {stables[0]} under signs and exchange of the basis vectors and of the labels: {len(seen)} arrays;"
               f" equal to the set of the 8 stable arrays: {seen == set(stables)}")
    assert seen == set(stables)
    out.append("")


def part_e(out):
    out.append("(E) the 3 kept linear forms at N = 16 (n = 2); exact integers")
    n = 2
    x = C.placed(8, S_EXAMPLE, (6, 7), (0, 1))
    T = all_blocks(n, x)
    T1 = np.array(tri_sandwich(T), dtype=np.int64)
    mu = (4 * n ** 3) ** 4
    assert (tri_sandwich(T1) == mu * T.astype(object)).all()
    Ja, Jb = C.jacobian(T), C.jacobian(T1)
    W = C.orbit_directions(T)
    t = T.reshape(-1)
    inner = {}
    for p_ in (0, 1):
        phi = np.zeros((8, 8, 8), dtype=np.int64)
        for i in (6, 7):
            phi[i, p_, i] = 1
        inner[f"tr M_{p_} over the pair (6,7)"] = phi
    inner["dI1"] = 2 * np.transpose(x, (2, 1, 0))
    forms = {}
    for name, phi in inner.items():
        forms[f"sum over all {n ** 3} block triples of [{name}]"] = np.kron(np.ones((n, n, n), dtype=np.int64), phi).reshape(-1)
    for p_ in (0, 1):
        for Jblock in range(n):
            phi = np.zeros((16, 16, 16), dtype=np.int64)
            for Ib in range(n):
                for i in (6, 7):
                    phi[8 * Ib + i, 8 * Jblock + p_, 8 * Ib + i] = 1
            forms[f"trace of the full 16x16 slice with label (block {Jblock}, inner {p_})"] = phi.reshape(-1)
    forms["dI1 of the 16x16x16 array (2 T_kji)"] = (2 * np.transpose(T, (2, 1, 0))).reshape(-1)
    out.append("  form | 0 on the changes of reading | 0 on T | Phi J2 = (4 n^3)^4 Phi")
    kept = []
    for name, phi in forms.items():
        po = phi.astype(object)
        on_orbit = bool((po @ W.astype(object) == 0).all())
        on_T = int(po @ t.astype(object)) == 0
        v = (po @ Jb.astype(object)) @ Ja.astype(object)
        eig = bool((v == mu * po).all())
        out.append(f"    {name} | {on_orbit} | {on_T} | {eig}")
        if on_orbit and on_T and eig:
            kept.append(phi)
    r = C.rank_exact(np.array(kept)) if kept else 0
    out.append(f"  kept forms among these: {len(kept)}, exact rank {r}")
    out.append("")


def main():
    out = []
    stables = stable_arrays()
    out.append(f"stable period-2 arrays (period 2, the two slices do not commute): {len(stables)}")
    assert len(stables) == 8 and S_EXAMPLE in stables
    out.append("")
    part_a(out, stables)
    part_b(out)
    part_c(out)
    part_d(out, stables)
    part_e(out)
    text = "\n".join(out) + "\n"
    res = HERE / "results" / (pathlib.Path(__file__).stem + ".txt")
    res.write_text(text, encoding="utf-8")
    print(text)
    print("saved:", res.name)


if __name__ == "__main__":
    main()
