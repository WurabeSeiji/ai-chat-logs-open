#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Hexagon paper, Experiment 7: the two-block family as a one-dimensional "ratio map" (exact; no random numbers).

By Theorem 8.1, Tri maps T(x, y) = x f + y T_hVV to P0 f + P1 T_hVV, so on rays the dynamics of F inside the
two-block plane is the one-dimensional map r -> g(r) = P0(r, 1) / P1(r, 1), r = x / y. Crystals are fixed points
of g, and the multiplier of F along the plane at a crystal is g'(r*) (the tangent of the ray direction).

(a) phi itself (G2 3-form on R^7 built from the octonion table) split into the su(2) block (the line {0,1,2},
    6 entries) and the rest (36 entries): Tri(x A + y B) is computed exactly with integers/sympy; P0, P1, g(r),
    the fixed points of g, and g' there. Tri(phi) = 3 phi for the unnormalised integer table (|phi|^2 = 42).
(b) The same for the Fibonacci flat crystals (N, k) = (2,1), (5,3), (13,8), (34,21), (89,55) using the
    formulae of Theorem 8.1 with h = N, I_V = k, C2 = (N^2 - 1)/(2N) (exact rationals): the anti-Jacobi root
    r* = -k/N, g'(r*), P1(r*), and the Jacobi root r = 1 with g'(1).
(c) Iteration of g in mpmath 50 digits from deterministic starts near the fixed point r = 1 of (a) and elsewhere:
    number of steps until |r| > 1e30 (i.e. the ray tends to the pure su(2) block, y -> 0).
(d) On the G2-invariant subspace V5 (Section 6): the images of W = {x1 = x2 = -x3} under Tri and Tri^2 (exact sympy).
(e) The in-plane multiplier at the flat crystal as a function of (N, k) (exact symbolic), its values and the in-plane
    kappa-window kappa < 2/(1 - g') of convention A for the Fibonacci valleys m = 1..10, and the limits as k/N -> 1/phi.
"""
import sys

import mpmath as mp
import sympy as sp

from hexagon_exp1_composition_tables_exact_v0 import table

OUT = "results/hexagon_exp7_two_block_ratio_map_exact_v0.txt"
_lines = []


def log(s=""):
    print(s, flush=True)
    _lines.append(str(s))


def tri_dict(T):
    R = {}
    for (i, p, q), v1 in T.items():
        for (q2, j, r), v2 in T.items():
            if q2 != q:
                continue
            for (r2, p2, k), v3 in T.items():
                if r2 == r and p2 == p:
                    R[(i, j, k)] = sp.expand(R.get((i, j, k), 0) + v1 * v2 * v3)
    return {k: v for k, v in R.items() if v != 0}


def main():
    O = table(8)
    phi = {(a - 1, b - 1, c - 1): O[a][b][c] for a in range(1, 8) for b in range(1, 8) for c in range(1, 8)
           if O[a][b][c] != 0 and len({a, b, c}) == 3}
    log("Experiment 7: the two-block ratio map (exact)")
    log("")
    log("(a) phi from the octonion table, split into the su(2) block on {0,1,2} and the rest")
    P = tri_dict(phi)
    ratios = {sp.Rational(P.get(k, 0), v) for k, v in phi.items()}
    log(f"   phi: {len(phi)} non-zero entries (|phi|^2 = {sum(v * v for v in phi.values())}); Tri(phi) = c phi with c in {ratios};"
        f" entries of Tri(phi) outside supp(phi): {len(set(P) - set(phi))}")
    h = {0, 1, 2}
    A = {k: v for k, v in phi.items() if set(k) <= h}
    B = {k: v for k, v in phi.items() if not set(k) <= h}
    x, y, r = sp.symbols("x y r")
    T = {k: (x * v if k in A else y * v) for k, v in phi.items()}
    R = tri_dict(T)
    P0 = {sp.factor(R[k] / v) for k, v in A.items()}
    P1 = {sp.factor(R[k] / v) for k, v in B.items()}
    log(f"   block sizes: su(2) block {len(A)} entries, rest {len(B)} entries; extra entries of Tri outside supp(phi): {len(set(R) - set(phi))}")
    log(f"   Tri(x A + y B) = P0 A + P1 B with P0 = {P0}, P1 = {P1}")
    p0, p1 = list(P0)[0], list(P1)[0]
    g = sp.simplify((p0 / p1).subs({x: r, y: 1}))
    log(f"   ratio map g(r) = P0(r,1)/P1(r,1) = {g}")
    for f in sp.solve(sp.Eq(p0.subs({x: r, y: 1}), r * p1.subs({x: r, y: 1})), r):
        log(f"   fixed point r* = {f}: g'(r*) = {sp.nsimplify(sp.simplify(sp.diff(g, r).subs(r, f)))}, P1(r*,1) = {sp.simplify(p1.subs({x: f, y: 1}))}")
    log(f"   pure su(2) block: Tri(A) = {sp.simplify(p0.subs({x: 1, y: 0}))} A")
    log("")
    log("(b) Fibonacci flat crystals in the family su(N) + k(N + Nbar) (Theorem 8.1 coefficients, exact)")
    for N, k in ((2, 1), (5, 3), (13, 8), (34, 21), (89, 55)):
        hN, I, C2 = sp.Integer(N), sp.Integer(k), sp.Rational(N * N - 1, 2 * N)
        Q0 = -hN / 2 * r ** 3 - I / 2
        Q1 = -hN / 2 * r + (hN / 2 - C2)
        gg = Q0 / Q1
        rs = sp.Rational(-k, N)
        assert sp.simplify(Q0.subs(r, rs) - rs * Q1.subs(r, rs)) == 0
        log(f"   (N,k) = ({N},{k}): anti-Jacobi root r* = {rs}: g'(r*) = {sp.simplify(sp.diff(gg, r).subs(r, rs))}"
            f" (|g'| > 1: {abs(sp.diff(gg, r).subs(r, rs)) > 1}), P1(r*) = {sp.simplify(Q1.subs(r, rs))};"
            f"  r = 1 (the untruncated sign): P0(1)-P1(1) = -Q(1) = {sp.simplify(Q0.subs(r, 1) - Q1.subs(r, 1))} (a crystal only if 0);"
            f" real roots of Q: {[sp.nsimplify(z) for z in sp.Poly(sp.expand(-2 * (Q0 - r * Q1)), r).real_roots()]}")
    log("")
    log("(c) iteration of the ratio map of (a) in mpmath 50 digits; stop when |r| > 1e30 (ray -> pure su(2) block)")
    mp.mp.dps = 50
    gm = lambda t: (4 - t ** 3) / (2 * t + 1)
    for r0 in ("1.000001", "0.999999", "1.01", "0.99", "0.5", "2", "-1", "-0.4", "-0.6", "10", "-10", "0"):
        t = mp.mpf(r0)
        n = 0
        while n < 200 and abs(t) <= mp.mpf(10) ** 30 and 2 * t + 1 != 0:
            t = gm(t)
            n += 1
        log(f"   r0 = {r0:>9s}: {'|r| > 1e30' if abs(t) > mp.mpf(10) ** 30 else 'stopped'} after {n} steps")

    log("")
    log("(d) V5: images of W = {x1 = x2 = -x3} under Tri and Tri^2 (exact)")
    s7 = sp.sqrt(7)
    a_, t_, b_ = sp.symbols("a t b")

    def tri5(v):
        x0, x1, x2, x3, x4 = v
        return [x0 ** 3 + x1 * x2 * x3 / s7, x0 * x1 * x2 / s7 + x1 ** 2 * x3 / 7 + x1 * x4 ** 2 / 7,
                x0 * x1 * x3 / s7 + x2 ** 3 / 7 - x2 * x4 ** 2 / 7, x0 * x2 * x3 / s7 + x1 * x3 ** 2 / 7 + x3 * x4 ** 2 / 7,
                -sp.Rational(2, 7) * x1 * x3 * x4 + x2 ** 2 * x4 / 7 + x4 ** 3 / 14]
    w = [a_, t_, t_, -t_, b_]
    y1 = [sp.expand(e) for e in tri5(w)]
    y2 = [sp.expand(e) for e in tri5(y1)]
    log(f"   Tri(W):   x2' - x3' = {sp.factor(y1[2] - y1[3])},  x1' + x2' = {sp.factor(y1[1] + y1[2])},  x1' - x2' = {sp.factor(y1[1] - y1[2])}")
    log(f"   => Tri(W) lies in W' = {{x2 = x3 = -x1}}")
    log(f"   Tri^2(W): x1'' - x2'' = {sp.factor(y2[1] - y2[2])},  x1'' + x3'' = {sp.factor(y2[1] + y2[3])}  => Tri^2(W) lies in W")

    log("")
    log("(e) in-plane multiplier at the flat crystal and the in-plane kappa-window (exact)")
    Ns, ks_, rr = sp.symbols("N k r", positive=True)
    C2s = (Ns ** 2 - 1) / (2 * Ns)
    Q0s = -Ns / 2 * rr ** 3 - ks_ / 2
    Q1s = -Ns / 2 * rr + (Ns / 2 - C2s)
    gps = sp.factor(sp.simplify(((sp.diff(Q0s, rr) - rr * sp.diff(Q1s, rr)) / Q1s).subs(rr, -ks_ / Ns)))
    log(f"   g'(r* = -k/N) = {gps}   (general N, k with C2 = (N^2-1)/(2N), I_V = k, h = N)")
    Fb = [1, 1]
    while len(Fb) < 24:
        Fb.append(Fb[-1] + Fb[-2])
    for mm in range(1, 11):
        NN, kk = Fb[2 * mm], Fb[2 * mm - 1]
        gv = sp.Rational(-kk * (NN + 3 * kk), NN * kk + 1)
        kw = sp.Rational(2) / (1 - gv)
        log(f"   m = {mm:2d}: (N,k) = ({NN},{kk}), k/N = {float(sp.Rational(kk, NN)):.9f}, g' = {gv} = {float(gv):.9f},"
            f" kappa-window kappa < {kw} = {float(kw):.9f}")
    phi_ = (1 + sp.sqrt(5)) / 2
    glim = sp.nsimplify(-(1 + 3 / phi_))
    log(f"   limit k/N -> 1/phi: g' -> {sp.simplify(glim)} = {float(glim):.12f}; kappa-window -> {sp.simplify(2 / (1 - glim))} = {float(2 / (1 - glim)):.12f}")
    with open(OUT, "w", encoding="utf-8") as fh:
        fh.write("\n".join(_lines) + "\n")


if __name__ == "__main__":
    sys.exit(main())
