#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Hexagon paper, Experiment 2d: summary of the exploratory full scan of single-entry defects of O8
(hexagon_scratch/scan.py, run once in double precision; raw output hexagon_scratch/scan.json, 2392 s).

Scan (as run, full 512-component Tri, IEEE double, no random numbers):
  non-zero cells: all 64 cells x signs s = +1, -1 (s is the sign of the added defect, NOT relative to the entry)
                  x eps = 10^(-8 + 0.5 i), i = 0..16 (1e-8 ... 1), K = 3000 steps;
                  recorded r2 = |F(F(U)) - U| and orb = orbit residual r(U) at step K.
  zero cells:     all 448 cells, s = +1, eps = 1e-8, K = 3000 steps; recorded the first step (checked every 10
                  steps) with r > 0.5, and r2, orb at step K.
This program only reads scan.json and prints summaries; it does not recompute.
"""
import collections
import json
import pathlib
import sys

import numpy as np

from hexagon_exp1_composition_tables_exact_v0 import table

HERE = pathlib.Path(__file__).resolve().parent
OUT = "results/hexagon_exp2d_full_scan_summary_v0.txt"
_lines = []


def log(s=""):
    print(s, flush=True)
    _lines.append(str(s))


def cls(c):
    i, j, k = c
    if min(c) > 0:
        return "abc"
    if c == (0, 0, 0):
        return "000"
    return ["0aa", "a0a", "aa0"][[i, j, k].index(0)]


def main():
    O = np.array(table(8))
    R = json.load(open(HERE / "hexagon_scratch" / "scan.json"))
    nz = [r for r in R if r["kind"] == "nz"]
    zc = [r for r in R if r["kind"] == "zc"]
    log("Experiment 2d: summary of the exploratory full scan (hexagon_scratch/scan.json)")
    log(f"   records: non-zero-cell runs {len(nz)} (64 cells x 2 signs x 17 eps), zero-cell runs {len(zc)}")
    log("")
    log("(1) non-zero cells, all 128 (cell, sign) pairs per eps: r(U_3000) and the period-2 residual r2")
    log("    eps        r2<1e-12   r min      r median   r max      median r/eps")
    for e in sorted({r["eps"] for r in nz}):
        rs = [r for r in nz if r["eps"] == e]
        o = np.array([r["orb"] for r in rs])
        c = sum(r["r2"] < 1e-12 for r in rs)
        log(f"    {e:8.2e}   {c:3d}/128    {o.min():.2e}   {np.median(o):.2e}   {o.max():.2e}   {np.median(o) / e:.2f}")
    log("")
    log("(2) by class and relative sign rel = sign * entry (+1: |entry| enlarged), log10 r(U_3000) (all cells of a class)")
    for e in sorted({r["eps"] for r in nz}):
        if e < 0.05:
            continue
        d = collections.defaultdict(list)
        for r in nz:
            if r["eps"] == e:
                c = tuple(r["cell"])
                d[(cls(c), int(r["sign"] * O[c]))].append(round(float(np.log10(r["orb"])), 3))
        log(f"    eps = {e:.4g}:")
        for k in sorted(d):
            v = d[k]
            log(f"       {k[0]:4s} rel {k[1]:+d}: {len(v):2d} cells, log10 r in [{min(v)}, {max(v)}]")
    log("")
    log("(3) zero cells (eps = 1e-8): first step (multiple of 10) with r > 0.5")
    st = collections.Counter(r["depart_step"] for r in zc)
    log(f"    {dict(sorted(st.items(), key=lambda t: (t[0] is None, t[0] or 0)))}; never departed: {st.get(None, 0)}")
    o = np.array([r["orb"] for r in zc])
    log(f"    r(U_3000): min {o.min():.3g}, median {np.median(o):.3g}, max {o.max():.3g} (9.9 = wrong Gram signature)")
    with open(OUT, "w", encoding="utf-8") as fh:
        fh.write("\n".join(_lines) + "\n")


if __name__ == "__main__":
    sys.exit(main())
