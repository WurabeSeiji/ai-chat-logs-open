#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""育ち続ける向きは何種類あるか。走行の向きから出発して集める。新しい走行はしない。2026-12-24
出発点: 走行 2p14, 2p12, 2p11, 2p10 の平均した向き u_n のうち、g(u_n) が正のもの、STEP 歩おき。乱数は使わない。
それぞれから Q(u, u) = g u を解き（exact_14 の ray）、g > 1e-6 で残り < 1e-12 のものを残す。g の値と、2 Q(u, .)/g の固有値の並びで種類に分ける。
言えること: 走行の通った所の近くにある種類。全部の種類を尽くした証明ではない。
出力: slow/kinds_of_growing_directions.txt, .npz
"""
import importlib, multiprocessing as mp
from collections import defaultdict
import numpy as np
E14 = importlib.import_module("exact_14_peaks_that_come_back_and_the_last_one_direction_and_growth_20261224"); STEP = 40


def one(a):
    nm, n, u = a; v, k, res, w = E14.ray(u)
    if not (res < 1e-12 and k > 1e-6): return nm, n, E14.g(u), None
    lm = np.linalg.eigvals(2 * np.einsum("abm,a->mb", E14.Q, v) / k); return nm, n, E14.g(u), (k, v, lm)


if __name__ == "__main__":
    todo = []
    for nm in ("2p14", "2p12", "2p11", "2p10"):
        m = E14.smooth(E14.Z[nm]); m /= np.linalg.norm(m, axis=1)[:, None]; todo += [(nm, n, m[n]) for n in range(0, len(m), STEP) if E14.g(m[n]) > 0]
    with mp.Pool(8) as p: R = p.map(one, todo, chunksize=4)
    kinds = defaultdict(list)
    for nm, n, g0, r in R:
        if r: v, c = np.unique(np.round(r[2].real, 4) + 0., return_counts=True); kinds[round(r[0], 6), tuple(zip(v.tolist(), c.tolist())), round(float(abs(r[2].imag).max()), 4)].append((nm, n, round(g0, 3), r[1]))
    T = [f"{len(R)} starts, {sum(r[3] is not None for r in R)} reach a growing direction, {len(kinds)} kinds"]
    for (k, e, im), l in sorted(kinds.items(), key=lambda q: -len(q[1])): T.append(f"g {k}: {len(l)} times (" + ", ".join(f"{a} {b} g {c}" for a, b, c, _ in l[:4]) + f"); 2Q(u,.)/g: " + ", ".join(f"{a:g} x{b}" for a, b in e[:14]) + (" ..." if len(e) > 14 else "") + f"; imaginary part {im}")
    print("\n".join(t[:420] for t in T)); (E14.SLOW / "kinds_of_growing_directions.txt").write_text("\n".join(T) + "\n"); np.savez_compressed(E14.SLOW / "kinds_of_growing_directions.npz", g=[k[0] for k in kinds], u=[l[0][3] for l in kinds.values()])
