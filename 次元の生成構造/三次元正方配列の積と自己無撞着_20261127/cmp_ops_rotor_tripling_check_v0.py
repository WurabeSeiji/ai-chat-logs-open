#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Antigravity 実験 3 の |λ| = 1/2 固定点（2 成分回転子 U_abc = -U_cba = 1/√2）の検算（Claude Code）
  1. 回転子が Tri(U) = -U/2 を満たすか（N = 3）
  2. 回転子の接空間スペクトル（N = 3, 8）と最大乗数の方向
  3. 中央添字 b を固定した 2×2 スライス M = R(θ)（(a,c) 平面の回転）で、Tri が M ↦ M^3、
     すなわち角度の 3 倍写像 θ ↦ 3θ になること
乱数なし。
"""
import collections

import numpy as np

from cmp_ops_common_v0 import linearize, op_tri


def rotor(N):
    U = np.zeros((N, N, N))
    U[0, 1, 2], U[2, 1, 0] = 1 / np.sqrt(2), -1 / np.sqrt(2)
    return U


def slice_tensor(N, th):
    T = np.zeros((N, N, N))
    c, s = np.cos(th), np.sin(th)
    T[0, 1, 0], T[0, 1, 2], T[2, 1, 0], T[2, 1, 2] = c, -s, s, c
    return T


U = rotor(3)
P = op_tri(U)
lam = float(np.vdot(P, U))
print(f"[1] rotor N=3: Tri(U) = λU with λ = {lam:+.6f}, residual {np.linalg.norm(P - lam * U):.1e}")
for N in (3, 8):
    U = rotor(N)
    n = U.size
    lam = float(np.vdot(op_tri(U), U))
    J = np.zeros((n, n))
    for a in range(n):
        d = np.zeros(n)
        d[a] = 1.0
        J[:, a] = linearize(op_tri, U, d.reshape(U.shape)).ravel() / lam
    u = U.ravel()
    Pt = np.eye(n) - np.outer(u, u)
    ev, EV = np.linalg.eig(Pt @ J @ Pt)
    c = collections.Counter(np.round(np.abs(ev), 6) + 0.0)
    k = int(np.argmax(np.abs(ev)))
    v = np.real(EV[:, k])
    v /= np.abs(v).max()
    nz = {tuple(int(x) for x in np.unravel_index(i, U.shape)): round(float(v[i]), 3) for i in np.nonzero(np.abs(v) > 1e-9)[0]}
    print(f"[2] rotor N={N}: |μ| spectrum {sorted(c.items(), key=lambda t: -t[0])}; top μ = {ev[k].real:+.6f}, direction {nz}")
print("[3] slice M = R(θ) in the (a,c)=(0,2) plane with middle index b=1:")
for th in (0.3, np.pi / 2, 1.0):
    P = op_tri(slice_tensor(3, th))
    M = P[np.ix_([0, 2], [1], [0, 2])][:, 0, :]
    ang = np.arctan2(M[1, 0], M[0, 0]) % (2 * np.pi)
    print(f"    θ = {th:.4f} -> angle of Tri = {ang:.4f}, 3θ mod 2π = {(3 * th) % (2 * np.pi):.4f}, "
          f"|M| = {np.hypot(M[0, 0], M[1, 0]):.4f}, entries outside slice = {np.abs(P).sum() - np.abs(M).sum():.1e}")
