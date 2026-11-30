#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Tri と四面体（K4）型 4 次不変量の関係の検算。

  I(T) = <T, Tri(T)> = Σ T_ijk T_ipq T_qjr T_rpk   （4 頂点が互いに全て結ばれた K4 縮約）
  完全反対称・完全対称の T では ∇I = 4 Tri(T)、一般の非対称 T では一致しないことを確かめる。
初期テンソルは乱数を使わず、三角関数で決定論的に置く。勾配は中心差分（I は 4 次なので誤差は ε^2 項のみ）。
"""
import itertools

import numpy as np

N = 6
i, j, k = np.indices((N, N, N))
B = np.sin(1.0 * i + 2.0 * j + 3.0 * k + 1.0) + 0.3 * np.cos(2.0 * i * j - k)


def tri(T):
    return np.einsum("ipq,qjr,rpk->ijk", T, T, T, optimize=True)


def inv_I(T):
    return float(np.sum(T * tri(T)))


def grad(T, eps=1e-6):
    G = np.zeros_like(T)
    for idx in np.ndindex(T.shape):
        d = np.zeros_like(T)
        d[idx] = eps
        G[idx] = (inv_I(T + d) - inv_I(T - d)) / (2 * eps)
    return G


def symmetrize(B, anti):
    out = np.zeros_like(B)
    for p in itertools.permutations(range(3)):
        s = np.linalg.det(np.eye(3)[list(p)]) if anti else 1.0
        out += s * np.transpose(B, p)
    return out / 6.0


for name, T in [("general (non-symmetric)", B),
                ("totally antisymmetric", symmetrize(B, True)),
                ("totally symmetric", symmetrize(B, False))]:
    G = grad(T)
    rel = np.linalg.norm(G - 4 * tri(T)) / np.linalg.norm(4 * tri(T))
    print(f"{name:<26}: ||grad I - 4 Tri|| / ||4 Tri|| = {rel:.3e}")
