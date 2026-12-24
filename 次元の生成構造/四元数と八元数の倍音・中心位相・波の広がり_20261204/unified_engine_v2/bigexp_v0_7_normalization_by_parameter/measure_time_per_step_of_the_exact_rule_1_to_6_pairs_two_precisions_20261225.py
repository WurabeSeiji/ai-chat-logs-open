#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""1 歩にかかる時間だけを測る（実験計画_粒の数を1から6まで… の 7 節）。動きの結果は読まず、根拠にも使わない。2026-12-25
式は analysis_pairs_with_any_axes_…py の mirror。始めの値は計画 3.2 節の位相と、軸 i, j, k の繰り返し（時間の測定用）。
1 歩 = 式 1 回 ＋ 角（Z-W、Z-Z、W-W の全部の組）の計算。大きさは 3 乗で進み指数が 6,000 歩で約 9,500 ビットになるので、
始めの近く（指数が小さい）と、指数を 3^5900 にした所の両方で測る。
出力: runs/pairs_1_to_6_20261225/timing/time_per_step.tsv
"""
import importlib, time
from fractions import Fraction as Q
import mpmath as mp
P = importlib.import_module("analysis_pairs_with_any_axes_exact_rule_as_mirror_images_of_4_vectors_proof_and_long_iteration_multiprecision_20261223")
OUT = P.H / "runs/pairs_1_to_6_20261225/timing"; UNIT = [(3, 4, 5), (5, 12, 13), (8, 15, 17), (7, 24, 25), (20, 21, 29), (12, 35, 37)]; STEPS = 20


def one(M, bits, big):
    mp.mp.prec = bits; s = mp.ldexp(mp.mpf(1), 3 ** 5900) if big else mp.mpf(1); Z, W = [], []
    for m, (a, b, c) in enumerate(UNIT[:M]):
        w = [mp.mpf(a) / c, mp.mpf(0), mp.mpf(0), mp.mpf(0)]; w[1 + m % 3] = -mp.mpf(b) / c; Z.append([s, mp.mpf(0), mp.mpf(0), mp.mpf(0)]); W.append([s * x for x in w])
    Z[-1][3] += s * mp.ldexp(mp.mpf(1), -52); t0 = time.perf_counter()
    for _ in range(STEPS):
        V = Z + W; n = [mp.sqrt(P.dot(v, v)) for v in V]; [P.dot(V[a], V[b]) / n[a] / n[b] for a in range(2 * M) for b in range(a)]; Z, W = P.mirror(Z, W)
    return (time.perf_counter() - t0) / STEPS


if __name__ == "__main__":
    L = ["pairs\tbits\texponent\tseconds_per_step"]; print("mpmath backend", mp.libmp.BACKEND)
    for M in range(1, 7):
        for bits in (12288, 24576):
            for big in (False, True):
                L.append(f"{M}\t{bits}\t{'large' if big else 'small'}\t{one(M, bits, big):.6g}"); print(L[-1], flush=True)
    (OUT / "time_per_step.tsv").write_text("\n".join(L) + "\n")
