#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""検算：どんな配列でも、Tri の 1 歩では「回転の量」の合計がちょうど 0 になる恒等式。2026-12-22
M_b = T[:, b, :]、N_b = Σ_p M_p M_b M_p （= Tri(T)[:, b, :]）とすると、Σ_b N_b M_b = Σ_{p,b} M_p M_b M_p M_b = Σ_p M_p N_p なので
  (1) Σ_b (N_b M_b − M_b N_b) = 0、  (2) tr(M_a N_b) = tr(M_b N_a)。
決まった整数の配列（((7k² + 3k) mod 11) − 5）で N = 2..5 を確かめる。乱数なし。出力: results/<このファイル名>.txt
"""
import pathlib
import numpy as np
out = []
for n in (2, 3, 4, 5):
    T = np.array([((7 * k * k + 3 * k) % 11) - 5 for k in range(n ** 3)], dtype=object).reshape(n, n, n)
    R = range(n)
    N = np.array([[[sum(T[i, p, q] * T[q, j, r] * T[r, p, k] for p in R for q in R for r in R) for k in R] for j in R] for i in R], dtype=object)
    M, K = [T[:, b, :] for b in R], [N[:, b, :] for b in R]
    form = all((K[b] == sum(M[p].dot(M[b]).dot(M[p]) for p in R)).all() for b in R)
    J = sum(K[b].dot(M[b]) - M[b].dot(K[b]) for b in R)
    W = np.array([[(M[a] * K[b].T).sum() for b in R] for a in R])
    out.append(f"N = {n}: Tri = sum_p M_p M_b M_p: {form};  (1): {(J == 0).all()};  (2): {(W == W.T).all()};  Tri(T) not zero: {(N != 0).any()}")
print("\n".join(out))
pathlib.Path(__file__).resolve().parent.joinpath("results", pathlib.Path(__file__).stem + ".txt").write_text("\n".join(out) + "\n", encoding="utf-8")
