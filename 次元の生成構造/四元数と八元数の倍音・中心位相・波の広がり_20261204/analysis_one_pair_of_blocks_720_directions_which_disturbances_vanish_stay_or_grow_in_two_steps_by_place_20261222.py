#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""解析：粒 1 つ（減衰なし）の 2 歩の写像の 1 次の倍率（720 方向）を、乱れを置いた場所ごとに分ける。2026-12-22
場所: 位置 0, 1 が粒、2 が空き。板 0..3 が粒の板、4 が空の板。
  A 粒の板の、粒の塊（板 0,1 の 0→1、板 2,3 の 1→0）      64
  B 粒の板の、粒の 2 位置の間で、上の逆向きの塊            64
  C 粒の板の、同じ位置どうし（0→0, 1→1）                  128
  D 粒の板の、粒の位置と空きの間（0↔2, 1↔2）              256
  E 粒の板の、空きどうし（2→2）                           64
  F 空の板の、粒の 2 位置の中（2×2 の塊）                  64
  G 空の板の、そのほか                                     80
場所の組ごとに、別の場所へ移る成分があるか（あれば書く）と、その場所だけの倍率、2 歩で残る次元（階数）を書く。乱数なし。
出力: results/<このファイル名>.txt
"""
import collections, importlib.util, pathlib, sys
import numpy as np
sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
sp = importlib.util.spec_from_file_location("t", HERE / "run_three_pairs_of_blocks_with_quaternion_unit_plates_on_a_triangle_a_chain_or_apart_two_body_and_three_body_phases_with_and_without_damping_20261222.py")
R = importlib.util.module_from_spec(sp); sp.loader.exec_module(R)
M0 = R.make([(0, 1)], [0], [0], 3, 5); g0 = np.linalg.norm(R.tri(M0)); M1 = R.tri(M0) / g0; g1 = np.linalg.norm(R.tri(M1))
sg = np.array([np.sign((a * b).sum()) if a.any() else 1 for a, b in zip(R.tri(M1), M0)])
d1 = lambda M, X: np.array([sum(X[p] @ M[b] @ M[p] + M[p] @ X[b] @ M[p] + M[p] @ M[b] @ X[p] for p in range(5)) for b in range(5)])
D = M0.size; J1 = np.zeros((D, D)); J = np.zeros((D, D))
for c in range(D):
    X = np.zeros(D); X[c] = 1; Y = d1(M0, X.reshape(M0.shape)) / g0
    J1[:, c] = Y.ravel(); J[:, c] = (d1(M1, Y) / g1 * sg[:, None, None]).ravel()
def place(p, i, j):
    a, b = i // 4, j // 4
    if p == 4: return "F" if a < 2 and b < 2 else "G"
    if a == 2 and b == 2: return "E"
    if a == 2 or b == 2: return "D"
    if a == b: return "C"
    return "A" if (a, b) == ((0, 1) if p < 2 else (1, 0)) else "B"
lab = np.array([place(*np.unravel_index(n, M0.shape)) for n in range(D)])
cnt = lambda e: ", ".join(f"{k:g} x{v}" for k, v in sorted(collections.Counter(np.round(np.abs(e), 3).tolist()).items(), reverse=True))
out = [f"all {D}: {cnt(np.linalg.eigvals(J))}; rank of the two-step map {np.linalg.matrix_rank(J, tol=1e-9)}, rank of one step {np.linalg.matrix_rank(J1, tol=1e-9)}"]
for q in "ABCDEFG":
    k = lab == q
    to = {r: float(np.abs(J[np.ix_(lab == r, k)]).max()) for r in "ABCDEFG" if r != q}
    out.append(f"{q} ({int(k.sum())}): {cnt(np.linalg.eigvals(J[np.ix_(k, k)]))}; dimension left after 2 steps {np.linalg.matrix_rank(J[:, k], tol=1e-9)}; moves to other places: " + (", ".join(f"{r} {v:.2g}" for r, v in to.items() if v > 1e-12) or "no"))
print("\n".join(out)); (HERE / "results" / (pathlib.Path(__file__).stem + ".txt")).write_text("\n".join(out) + "\n", encoding="utf-8")
