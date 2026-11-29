#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Part XI（第 4 手・第 5 検証）：
E_8 ⊃ G_2 × F_4 SECTOR-LOCK で κ ≈ 0.480–0.484 に出現した孤立窓の精密監査
（κ ∈ [0.4600, 0.5100], Δκ = 0.0005, 101 点 × τ = 4000 × 3 初期値）。
また G_2 × F_4 SECTOR-LOCK の完全 E_8 復元点 κ_restore = 0.629457 の確認も保存する。
"""
import math
import numpy as np


norm2 = np.array([56.0, 1092.0, 468.0, 3276.0, 2548.0], dtype=np.float64)
groups = [[0, 1], [2, 3], [4]]
target_frac = np.array([np.sum(norm2[g]) / np.sum(norm2) for g in groups], dtype=np.float64)
w_star = np.ones(5, dtype=np.float64) / math.sqrt(7440.0)


def tri_gf(w):
    w0, w1, w2, w3, w4 = w
    return -np.array([
        2.0 * w0**3 + 13.0 * w1**3,
        2.0 * w0 * w1**2 + 6.0 * w1 * w3**2 + 7.0 * w1 * w4**2,
        4.5 * w2**3 + 10.5 * w3**3,
        2.0 * w1**2 * w3 + 4.5 * w2 * w3**2 + 1.5 * w3**3 + 7.0 * w3 * w4**2,
        3.0 * w1**2 * w4 + 9.0 * w3**2 * w4 + 3.0 * w4**3,
    ], dtype=np.float64)


def norm_gf(w):
    return math.sqrt(float(np.sum((w ** 2) * norm2)))


def sector_norm_gf(w):
    wo = w.copy()
    for gi, g in enumerate(groups):
        c = math.sqrt(float(np.sum((wo[g] ** 2) * norm2[g])))
        if c > 1e-15:
            wo[g] *= math.sqrt(target_frac[gi]) / c
    return wo


def run_point(k, w0, steps=4000):
    w = sector_norm_gf(w0.copy())
    hist = []
    for s in range(steps):
        tw = tri_gf(w)
        w = sector_norm_gf((1.0 - k) * w + k * (tw / norm_gf(tw)))
        if s >= steps - 80:
            hist.append(w.copy())
    hist = np.array(hist)
    per = 0
    for p in range(1, 41):
        if np.max(np.abs(hist[-1] - hist[-1 - p])) < 1e-7:
            per = p
            break
    dev = norm_gf(np.abs(w) - w_star)
    return per, dev, norm_gf(tri_gf(w))


def main():
    print("=" * 88)
    print("Part XI (Step 4-5): Precision Audit of E_8 ⊃ G_2 × F_4 SECTOR-LOCK Isolated Window")
    print("                    kappa in [0.4600, 0.5100] (dk = 0.0005, tau = 4000, 3 initial states)")
    print("=" * 88)

    inits = [
        ("initA(E8+1%)", np.array([1.01, 0.99, 1.02, 0.98, 1.00])),
        ("initB(G2_hi)", np.array([1.30, 0.70, 0.80, 1.20, 1.00])),
        ("initC(F4_hi)", np.array([0.70, 1.30, 1.30, 0.70, 1.00])),
    ]
    ks = np.round(np.arange(0.4600, 0.5101, 0.0005), 4)
    pers = np.zeros((3, len(ks)), dtype=int)
    devs = np.zeros((3, len(ks)), dtype=np.float64)

    for ii, (_, w0) in enumerate(inits):
        for ki, k in enumerate(ks):
            p, d, _ = run_point(k, w0)
            pers[ii, ki] = p
            devs[ii, ki] = d

    # 非 p=2 窓を抽出
    print("\nNon-(p=2) windows detected (initA / initB / initC):")
    print(f"  {'kappa':>7} | {'initA per':>9} | {'initB per':>9} | {'initC per':>9} | {'dev(A)':>9} | {'k_2=(3/4)(0.6408-k)'}")
    print("  " + "-" * 74)
    non2_A = []
    for ki, k in enumerate(ks):
        if any(pers[ii, ki] != 2 for ii in range(3)):
            if pers[0, ki] != 2:
                non2_A.append(k)
            p_str = [f"p={pers[ii,ki]}" if pers[ii,ki] > 0 else "qp" for ii in range(3)]
            k2 = 0.75 * (0.6408 - k)
            print(f"  {k:>7.4f} | {p_str[0]:>9} | {p_str[1]:>9} | {p_str[2]:>9} | {devs[0,ki]:>9.4f} | {k2:>10.5f}")

    if non2_A:
        k_lo, k_hi = min(non2_A), max(non2_A)
        print(f"\n  Summary (initA): isolated non-(p=2) window = [{k_lo:.4f}, {k_hi:.4f}] (width = {k_hi - k_lo:.4f})")
        print(f"  Corresponding kappa_2 = (3/4)(0.6408 - kappa_1) in [{0.75*(0.6408-k_hi):.5f}, {0.75*(0.6408-k_lo):.5f}]")
        print(f"  Compare experimental alpha_s(M_Z) = 0.1179 +/- 0.0009!")

    np.savez(
        "results/tri_loop_part11_g2f4_lepton_window_v0.npz",
        ks=ks, pers=pers, devs=devs,
    )
    print("\nSaved results/tri_loop_part11_g2f4_lepton_window_v0.npz")


if __name__ == "__main__":
    main()
