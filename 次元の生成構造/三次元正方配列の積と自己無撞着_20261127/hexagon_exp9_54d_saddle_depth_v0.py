#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Hexagon 論文 実験 9：54 次元の結晶 U*（su(5) + 3(5+5bar)）の鞍の形とシードの谷の深さ（Λ³ の中、乱数なし）。

(a) 鞍の指数：U* における Λ³ の接方向の、純粋な写像 F の乗数 μ のうち |μ| > 1 のものの本数を数える
    （ARPACK で両端から 120 本ずつ求め、1 を超えるもの・-1 を下回るものを数える。求めた範囲の中で境目を越えて
    いることを確かめる）。
(b) シードの谷の深さ：U* + δ W（W_n = sin(0.7 n + 0.3) を Λ³ に射影し U* に直交させて規格化）、δ = 10^-k（k = 2..14）。
    純粋な写像（κ = 1）と κ = 0.3 の G_κ で、min(|U_n − U*|, |U_n + U*|) > 0.1 となる最初のステップ n_d を記録し、
    n_d を log10(1/δ) に対して直線で当てはめた傾きと、最大の乗数から予想される傾き 1/log10(ρ)（ρ = |1 − κ + κ μ_max|、
    κ = 1 では max|μ|）を比べる。行き先の λ も記録する。
"""
import sys
import time

import numpy as np
from scipy.sparse.linalg import LinearOperator, eigsh

import hexagon_exp6_54d_kappa_v0 as m

OUT = "results/hexagon_exp9_54d_saddle_depth_v0.txt"
_lines = []


def log(s=""):
    print(s, flush=True)
    _lines.append(str(s))


U0 = m.build_54()
LAM = float(np.vdot(m.tri(U0), U0))


def L(v):
    V = m.antisym(v.reshape(U0.shape))
    V = V - np.vdot(V, U0) * U0
    W = m.antisym(m.dtri(U0, V)) / LAM
    W = W - np.vdot(W, U0) * U0
    return W.ravel()


def Gk(U, k):
    P = m.tri(U)
    W = (1 - k) * U + k * P / np.linalg.norm(P)
    W = m.antisym(W)
    return W / np.linalg.norm(W)


def main():
    t0 = time.time()
    n = U0.size
    log("Experiment 9: saddle structure and seed-valley depth of the 54-dim crystal U* (no random numbers)")
    log(f"   lambda(U*) = {LAM:.15f}")
    op = LinearOperator((n, n), matvec=L, dtype=float)
    v0 = m.antisym(np.sin(np.arange(n, dtype=float) * 0.7 + 0.3).reshape(U0.shape)).ravel()
    wa = np.sort(eigsh(op, k=120, which="LA", v0=v0, tol=1e-8, return_eigenvectors=False))[::-1]
    wb = np.sort(eigsh(op, k=120, which="SA", v0=v0, tol=1e-8, return_eigenvectors=False))
    up = int(np.sum(wa > 1 + 1e-8))
    dn = int(np.sum(wb < -1 - 1e-8))
    log("(a) saddle index (pure map, tangent space of Lambda^3)")
    log(f"   120 largest multipliers: max {wa[0]:.9f}, min of these {wa[-1]:.9f}; number > 1: {up}"
        f" ({'complete: the 120th is below 1' if wa[-1] < 1 else 'INCOMPLETE: the 120th is still above 1'})")
    log(f"   120 smallest multipliers: min {wb[0]:.9f}, max of these {wb[-1]:.9f}; number < -1: {dn}"
        f" ({'complete: the 120th is above -1' if wb[-1] > -1 else 'INCOMPLETE: the 120th is still below -1'})")
    vals, cnt = np.unique(np.round(wa[wa > 1 + 1e-8], 6), return_counts=True)
    log("   multipliers > 1 with multiplicities: " + ", ".join(f"{v} (x{c})" for v, c in zip(vals[::-1], cnt[::-1])))
    vals, cnt = np.unique(np.round(wb[wb < -1 - 1e-8], 6), return_counts=True)
    log("   multipliers < -1 with multiplicities: " + ", ".join(f"{v} (x{c})" for v, c in zip(vals, cnt)))
    mu_max, mu_min = float(wa[0]), float(wb[0])
    log("")
    log("(b) seed-valley depth: steps n_d until the iterate leaves the 0.1-ball around +-U*")
    W = m.antisym(np.sin(np.arange(n, dtype=float) * 0.7 + 0.3).reshape(U0.shape))
    W = W - np.vdot(W, U0) * U0
    W /= np.linalg.norm(W)
    for kap in (1.0, 0.3):
        rho = max(abs(mu_max), abs(mu_min)) if kap == 1.0 else max(abs(1 - kap + kap * mu_max), abs(1 - kap + kap * mu_min))
        ks, nds = [], []
        for k in range(2, 15, 2):
            d = 10.0 ** (-k)
            U = (U0 + d * W) / np.linalg.norm(U0 + d * W)
            nd = None
            for s in range(1, 3000):
                U = Gk(U, kap)
                if min(np.linalg.norm(U - U0), np.linalg.norm(U + U0)) > 0.1:
                    nd = s
                    break
            for _ in range(2000):
                U = Gk(U, kap)
            lam = float(np.vdot(m.tri(U), U))
            ks.append(k)
            nds.append(nd)
            log(f"   kappa = {kap}: delta = 1e-{k:<2d}: n_d = {nd}; endpoint lambda after 2000 more steps {lam:+.6f}")
        b = np.polyfit(np.array(ks, float), np.array(nds, float), 1)[0]
        log(f"   kappa = {kap}: fitted steps per decade of 1/delta: {b:.4f}; predicted from the largest |multiplier| rho = {rho:.6f}:"
            f" 1/log10(rho) = {1 / np.log10(rho):.4f}")
    log(f"   elapsed {time.time() - t0:.0f} s")
    with open(OUT, "w", encoding="utf-8") as fh:
        fh.write("\n".join(_lines) + "\n")


if __name__ == "__main__":
    sys.exit(main())
