# -*- coding: utf-8 -*-
"""
Check, in exact integers, of two points raised by the AI review (Reviewer3) of the paper
'Localized Harmonic Structure and Base Wave in the Seedless State of the Triangle-Loop Product' (v1.0):

 (a) comment 4: in array 1, is the second index j told apart from the first and third indices i, k
     by the values of the state alone (sums of the slices at a fixed index)?
 (b) comment 11: are the two halves of array 1 along each index (index value 0 and index value 1)
     told apart, or is there a map that exchanges them, leaves the state unchanged up to one
     common factor, and commutes with Tri?

Array 1 (Eq. (2) of the paper), cells in the order (i,j,k) = 000, 001, ..., 111:
    sigma = (+1, +1, +1, -1, -1, -1, +1, -1)
Packed state for N = 8 (Eq. (3)): T[2a+x, 2b+y, 2c+z] = sigma[x,y,z].

No random numbers, no division, no normalization. Python integers only (numpy int64 / object).
Output: results/<this file name>.txt
"""
import itertools
import os
import sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "results", os.path.splitext(os.path.basename(__file__))[0] + ".txt")
lines = []


def say(s=""):
    print(s)
    lines.append(s)


def tri(T):
    # Tri(T)_ijk = sum_pqr T_ipq T_qjr T_rpk
    return np.einsum("ipq,qjr,rpk->ijk", T, T, T)


sigma = np.array([+1, +1, +1, -1, -1, -1, +1, -1], dtype=object).reshape(2, 2, 2)


def packed(N):
    P = N // 2
    return np.kron(np.ones((P, P, P), dtype=object), sigma)


def slice_sums(T, axis):
    other = tuple(a for a in range(3) if a != axis)
    return [int(v) for v in T.sum(axis=other)]


def slice_counts(T, axis):
    res = []
    for v in range(T.shape[axis]):
        s = np.take(T, v, axis=axis)
        res.append((int((s > 0).sum()), int((s < 0).sum())))
    return res


say("=" * 100)
say("(a) sums of the slices at a fixed index, and numbers of positive and negative cells in each slice")
say("=" * 100)
for name, T in (("array 1 (2x2x2)", sigma), ("packed state N = 8", packed(8))):
    say(name)
    for axis, lab in enumerate("ijk"):
        say("  index %s fixed: sums %s   (positive, negative) %s" % (lab, slice_sums(T, axis), slice_counts(T, axis)))
say()
say("multiplier h of the phase of a pair under one Tri (Section 3.2 of the paper): the cells whose sign")
say("changes under Tri (F) are those with i != k; this does not depend on j.")
T1 = tri(sigma)
F = [(i, j, k) for i, j, k in itertools.product(range(2), repeat=3) if int(T1[i, j, k]) * int(sigma[i, j, k]) < 0]
say("  Tri(sigma) = 4 * sigma with the sign changed on the cells F = %s" % (["%d%d%d" % c for c in F],))
say("  F is exactly {i != k}: %s" % (set(F) == {c for c in itertools.product(range(2), repeat=3) if c[0] != c[2]}))
hmap = {("U", "U"): 1, ("F", "U"): 3, ("F", "F"): 5, ("U", "F"): 7}


def kind(c):
    return "F" if c in F else "U"


for lab, axis in (("i", 0), ("j", 1), ("k", 2)):
    hs = set()
    for c in itertools.product(range(2), repeat=3):
        d = list(c)
        d[axis] = 1 - d[axis]
        d = tuple(d)
        hs.add(hmap[(kind(c), kind(d))])
    say("  ordered pairs of cells that differ only in %s: multipliers h = %s" % (lab, sorted(hs)))

say()
say("=" * 100)
say("(b) maps that exchange the two halves along each index")
say("=" * 100)


def flip(T, axes):
    for a in axes:
        T = np.flip(T, axis=a)
    return T


def m_ik(T):          # flip the index values of i and k together (value v -> n-1-v), then multiply by -1
    return -flip(T, (0, 2))


def m_j(T):           # flip the index value of j, and exchange the roles of the first and third indices
    return np.transpose(flip(T, (1,)), (2, 1, 0))


def flip_one(T, a):
    return flip(T, (a,))


say("candidate maps:")
say("  A: flip the values of i and k together, and multiply the whole array by -1")
say("  B: flip the value of j, and exchange the first and third indices (T_ijk -> T_kji)")
say("  C_i, C_j, C_k: flip the value of one index alone, with or without the factor -1")
for name, T in (("array 1 (2x2x2)", sigma), ("packed state N = 8", packed(8)), ("packed state N = 16", packed(16))):
    say(name)
    say("  A leaves the state unchanged: %s" % bool((m_ik(T) == T).all()))
    say("  B leaves the state unchanged: %s" % bool((m_j(T) == T).all()))
    for a, lab in enumerate("ijk"):
        say("  C_%s leaves the state unchanged: %s   with the factor -1: %s"
            % (lab, bool((flip_one(T, a) == T).all()), bool((-flip_one(T, a) == T).all())))
say()
say("A exchanges the half i = 0 with the half i = 1, and the half k = 0 with the half k = 1.")
say("B exchanges the half j = 0 with the half j = 1.")
say("(For the packed states the flip v -> N-1-v exchanges the values of equal parity classes 0 <-> 1 inside every block.)")
say()
say("covariance under Tri, checked on arrays whose cells are distinct integers (not on the state alone):")
ok_all = True
for n in (2, 3, 4):
    X = np.array([(7 * a * a + 3 * a + 1) % 101 - 50 for a in range(n ** 3)], dtype=object).reshape(n, n, n)
    a_ok = bool((tri(m_ik(X)) == m_ik(tri(X))).all())
    b_ok = bool((tri(m_j(X)) == m_j(tri(X))).all())
    cj_ok = bool((tri(flip_one(X, 1)) == flip_one(tri(X), 1)).all())
    ci_ok = bool((tri(flip_one(X, 0)) == flip_one(tri(X), 0)).all())
    ck_ok = bool((tri(flip_one(X, 2)) == flip_one(tri(X), 2)).all())
    say("  n = %d: Tri(A X) = A Tri(X): %s   Tri(B X) = B Tri(X): %s   "
        "flip of j alone commutes: %s   flip of i alone: %s   flip of k alone: %s" % (n, a_ok, b_ok, cj_ok, ci_ok, ck_ok))
    ok_all = ok_all and a_ok and b_ok
say()
say("A and B on the states after one and two applications of Tri (packed N = 8, amplitude 1):")
T = packed(8)
for step in (1, 2):
    T = tri(T)
    say("  step %d: |cell| = %d   A leaves it unchanged: %s   B leaves it unchanged: %s"
        % (step, abs(int(T[0, 0, 0])), bool((m_ik(T) == T).all()), bool((m_j(T) == T).all())))
say()
say("exchange of the first and third indices alone (T_ijk -> T_kji), without the flip of j:")
say("  leaves array 1 unchanged: %s   with the factor -1: %s"
    % (bool((np.transpose(sigma, (2, 1, 0)) == sigma).all()), bool((-np.transpose(sigma, (2, 1, 0)) == sigma).all())))
say()
say("summary")
say("  (a) the slices at fixed j have sum 0; the slices at fixed i or k have sums +-2 (array 1), 3:1 and 1:3.")
say("      The second index is told apart from the first and third by the values of the state.")
say("  (b) for each of the three indices there is a map that exchanges the two halves, leaves the state")
say("      unchanged, and commutes with Tri: A for i and k (with one common factor -1), B for j.")
say("      all covariance checks passed: %s" % ok_all)

os.makedirs(os.path.dirname(OUT), exist_ok=True)
with open(OUT, "w", encoding="utf-8") as f:
    f.write("\n".join(lines) + "\n")
    f.write("\ncommand: python3 %s\n" % os.path.basename(__file__))
    f.write("python %s, numpy %s\n" % (sys.version.split()[0], np.__version__))
