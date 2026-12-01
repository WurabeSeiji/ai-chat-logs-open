#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Hexagon paper, Experiment 2c: why float64 and 40-digit runs disagree near the upper window edge of
non-zero-cell defects of O8 (classes 0aa, aa0, imag). No random numbers.

Initial datum: O8 with the single non-zero entry at cell (1,2,3) (class imag) changed by a relative eps
(the same start() as Experiment 2).  Optionally a deterministic symmetry-breaking perturbation
eta * sin(n+1) is added to all 64 support cells n = 0..63, then the tensor is renormalised.

Map: the 64-cell restriction of F = Tri/|Tri| (Sparse64 of Experiment 2; exact restriction, checked there).

Output:
 (a) float64, eps = 1e-3 and 0.1: orbit residual at 2e4 .. 3.2e5 steps.
 (b) mpmath 40 digits, eps = 0.1, eta = 0, 1e-20, 1e-12: orbit residual at 1e4 .. 8e4 steps.
 (c) mpmath 40 digits, eps = 0.1: distance |x_eta(n) - x_0(n)| between the eta = 1e-20 run and the
     symmetric run, at n = 0, 5000, ..., 40000, and the growth factor per step fitted from it.
Interpretation is left to the paper; this script only records numbers.
"""
import sys
import time

import mpmath as mp

from hexagon_exp2_o8_defect_window_v0 import Dyn, O_INT, Sparse64
import numpy as np

OUT = "results/hexagon_exp2c_symmetry_protection_v0.txt"
_lines = []


def log(s=""):
    print(s, flush=True)
    _lines.append(str(s))


CELL = (1, 2, 3)


def perturb(x, eta):
    x = [v + mp.mpf(eta) * mp.sin(n + 1) for n, v in enumerate(x)]
    nr = mp.sqrt(sum(v * v for v in x))
    return [v / nr for v in x]


def main():
    t0 = time.time()
    d64 = Dyn(np.float64)
    s64 = Sparse64("f64")
    smp = Sparse64("mp")
    s = int(O_INT[CELL])
    log("Experiment 2c: symmetry protection of the non-zero-cell defect, cell (1,2,3) (class imag), rel +1")
    log("")
    log("(a) float64, 64-cell map")
    for eps in (1e-3, 1e-1):
        x, n, row = s64.start(CELL, s, eps), 0, []
        for K in (20000, 40000, 80000, 160000, 320000):
            while n < K:
                x, n = s64.F(x), n + 1
            row.append(f"{K}:{d64.orbit_residual(s64.full(x)):.3e}")
        log(f"   eps = {eps:g}: orbit_residual {row}")
    log("")
    log(f"(b) mpmath {mp.mp.dps} digits, eps = 0.1, symmetry-breaking eta * sin(n+1) on the 64 cells")
    for eta in (0, "1e-20", "1e-12"):
        x, n, row = smp.start(CELL, s, 0.1), 0, []
        if eta:
            x = perturb(x, eta)
        for K in (10000, 20000, 40000, 80000):
            while n < K:
                x, n = smp.F(x), n + 1
            row.append(f"{K}:{d64.orbit_residual(smp.full(x)):.3e}")
        log(f"   eta = {eta}: orbit_residual {row}")
    log("")
    log(f"(c) mpmath {mp.mp.dps} digits, eps = 0.1: separation between the eta = 1e-20 run and the symmetric run")
    x0 = smp.start(CELL, s, 0.1)
    x1 = perturb(list(x0), "1e-20")
    pts = []
    for n in range(0, 40001):
        if n % 5000 == 0:
            dist = mp.sqrt(sum((a - b) ** 2 for a, b in zip(x0, x1)))
            pts.append((n, dist))
            log(f"   n = {n:6d}: |x_eta - x_0| = {mp.nstr(dist, 6)}")
        x0, x1 = smp.F(x0), smp.F(x1)
    for (na, da), (nb, db) in zip(pts[1:], pts[2:]):
        g = mp.exp(mp.log(db / da) / (nb - na))
        log(f"   growth factor per step over [{na}, {nb}]: {mp.nstr(g, 8)}")
    log(f"   elapsed {time.time() - t0:.0f} s")
    with open(OUT, "w", encoding="utf-8") as fh:
        fh.write("\n".join(_lines) + "\n")


if __name__ == "__main__":
    sys.exit(main())
