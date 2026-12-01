#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Hexagon 論文 実験 2b：実験 2 の窓の上端で、倍精度と mpmath 40 桁の判定が食い違った種類について、
境目からの距離を変えて両者の判定を比べ、精度によらず判定が一致する範囲と、精度に敏感な帯の幅を求める（乱数なし）。
対象：元が 0 でないマスの種類 0aa（= aa0 と同じ値）と imag、欠陥の向き rel = ±1。
"""
import sys

import numpy as np

from hexagon_exp2_o8_defect_window_v0 import Dyn, O_INT, Sparse64, decide, sparse_run

OUT = "results/hexagon_exp2b_edge_sensitivity_v0.txt"
_lines = []


def log(s=""):
    print(s, flush=True)
    _lines.append(str(s))


EDGES = {("0aa", (0, 1, 1), +1): (0.19109530, 0.19109865), ("0aa", (0, 1, 1), -1): (0.21319702, 0.21320076),
         ("imag", (1, 2, 3), +1): (0.18859072, 0.18859404), ("imag", (1, 2, 3), -1): (0.20744826, 0.20745190)}


def main():
    d64 = Dyn(np.float64)
    s64, smp = Sparse64("f64"), Sparse64("mp")
    log("Experiment 2b: precision sensitivity near the upper window edge (float64 vs mpmath 40 digits), K = 40000 steps")
    for (cls, c, rel), (a, b) in EDGES.items():
        s = int(rel * O_INT[c])
        log(f"[{cls} rel{rel:+d}] float64 bisection bracket [{a}, {b}]")
        for off in (-1e-2, -1e-3, -1e-4, 1e-5, 1e-4, 1e-3, 3e-3, 1e-2, 3e-2):
            eps = (a if off < 0 else b) + off
            h1, e1 = sparse_run(s64, d64, c, s, eps, 40000)
            h2, e2 = sparse_run(smp, d64, c, s, eps, 40000)
            c1, c2 = decide(h1, e1), decide(h2, e2)
            log(f"   eps = {eps:.6f}: float64 {c1:9s} (res {e1:.3e})  mp40 {c2:9s} (res {e2:.3e})  {'agree' if c1 == c2 else 'DIFFER'}")
    with open(OUT, "w", encoding="utf-8") as fh:
        fh.write("\n".join(_lines) + "\n")


if __name__ == "__main__":
    sys.exit(main())
