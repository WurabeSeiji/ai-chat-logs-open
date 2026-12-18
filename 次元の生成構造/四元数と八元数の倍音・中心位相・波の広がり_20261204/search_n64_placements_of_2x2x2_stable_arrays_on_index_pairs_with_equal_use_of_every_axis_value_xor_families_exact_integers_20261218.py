#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""探索：N = 64 で、安定な 2×2×2 の配列を、どの軸のどの値も同じ回数だけ使うように複数置く置き方。整数の厳密計算。2026-12-18

木原さんの指示（12/18）：対角・入れ替えの置き方はスカスカなので、軸に配置される数が同じになるように複数置く
パターンを見つける。なるべく多く置きたい。

64 個の添字の値を 32 個の対 {2a, 2a+1}（a = 0..31）に分ける。置き方は「対の 3 つ組 (a, b, c) の集合 S」で、
(a, b, c) ∈ S のとき、i が対 a、j が対 b、k が対 c の 8 マスに配列 1 を置く：T = C ⊗ (配列 1)、C は 32×32×32 の 0/1 の配列。
Tri(C ⊗ X) = Tri(C) ⊗ Tri(X) なので、Tri(C) = λ C なら全体は配列 1 単独と同じ周期 2 で、置き場所は動かない。

ここで調べる族（t, h）、0 ≤ h ≤ t ≤ 5：
  32 個の対を、番号の上位ビットが同じ 2^t 個ずつの組に分ける（組の数は 32 / 2^t）。
  (a, b, c) ∈ S  ⇔  a, b, c が同じ組にあり、かつ組の中の番号（下位 t ビット）の排他的論理和 a xor b xor c の
                    上位 t − h ビットが 0（下位 h ビットは自由）。
  (t, h) = (0, 0) が対角、(5, 5) が全部を埋める置き方。
確かめること（全部整数）：
  1. 軸ごとの使用回数：i の対、j の対、k の対のそれぞれについて、その対を使う配列の数が全部同じ m か。
  2. 対の水準で Tri(C) = λ C が成り立つか（32×32×32 の全成分）。
  3. 64×64×64 の水準で、Tri(T) の 0 でないマスが T と同じ位置で、大きさが全部同じ（倍率）、符号が Tri(配列 1) の並びか、
     さらに Tri(Tri(T)) が T の定数倍に戻るか（マスの数が 70,000 以下の置き方だけ。疎な和で計算）。
乱数・割り算・正規化なし。調べるのはこの族だけで、条件を満たす置き方の全部ではない。
出力: results/<このファイル名>.txt と .tsv
使い方: python3 このファイル
"""
import collections
import pathlib
import sys

import numpy as np

sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
OUT = HERE / "results" / pathlib.Path(__file__).stem
ARRAY1 = (1, 1, 1, -1, -1, -1, 1, -1)
R2 = range(2)


def in_family(a, b, c, t, h):
    if not (a >> t == b >> t == c >> t):
        return False
    x = (a ^ b ^ c) & ((1 << t) - 1)
    return x >> h == 0


def coefficient(t, h):
    C = np.zeros((32, 32, 32), dtype=np.int64)
    for a in range(32):
        for b in range(32):
            for c in range(32):
                if in_family(a, b, c, t, h):
                    C[a, b, c] = 1
    return C


def tri_dense(C):
    A = np.einsum("ipq,qjr->ipjr", C, C)
    return np.einsum("ipjr,rpk->ijk", A, C)


def tri_sparse(cells):
    """cells: {(i, j, k): 整数}。Tri(T)_ijk = Σ T_ipq T_qjr T_rpk を疎な和で。"""
    by_first = collections.defaultdict(list)          # q -> [(j, r, v)]
    by_first_mid = collections.defaultdict(list)      # (r, p) -> [(k, v)]
    for (i, j, k), v in cells.items():
        by_first[i].append((j, k, v))
        by_first_mid[(i, j)].append((k, v))
    out = collections.defaultdict(int)
    for (i, p, q), v1 in cells.items():
        for j, r, v2 in by_first[q]:
            for k, v3 in by_first_mid.get((r, p), ()):
                out[(i, j, k)] += v1 * v2 * v3
    return {idx: v for idx, v in out.items() if v != 0}


def check_64(C):
    T = {(2 * a + x, 2 * b + y, 2 * c + z): ARRAY1[4 * x + 2 * y + z]
         for a, b, c in zip(*np.nonzero(C)) for x in R2 for y in R2 for z in R2}
    F = tri_sparse(T)
    same_cells = set(F) == set(T)
    mags = {abs(v) for v in F.values()}
    X = [[[ARRAY1[4 * x + 2 * y + z] for z in R2] for y in R2] for x in R2]
    T1 = [[[sum(X[i][p][q] * X[q][j][r] * X[r][p][k] for p in R2 for q in R2 for r in R2) for k in R2] for j in R2] for i in R2]
    sign_ok = same_cells and all((v > 0) == (T1[i % 2][j % 2][k % 2] > 0) for (i, j, k), v in F.items())
    m1 = mags.pop() if len(mags) == 1 else None
    back = None
    if same_cells and m1:
        S = {idx: (1 if v > 0 else -1) for idx, v in F.items()}
        G = tri_sparse(S)
        mg = {abs(v) for v in G.values()}
        back = set(G) == set(T) and len(mg) == 1 and all((G[idx] > 0) == (T[idx] > 0) for idx in T)
    return len(T), same_cells, m1, sign_ok, back


def main():
    rows = []
    txt = ["family (t, h): pairs in groups of 2^t; (a,b,c) placed iff same group and the top t-h bits of the local a xor b xor c are 0",
           "t h | arrays | cells | fill of 64^3 | uses of each i-pair, j-pair, k-pair (min..max) | Tri(C) = lambda C at pair level, lambda | 64^3 check: same cells, multiplier, sign of Tri(array 1), back to T after 2 steps"]
    for t in range(6):
        for h in range(t + 1):
            C = coefficient(t, h)
            n = int(C.sum())
            use = [C.sum(axis=ax) for ax in ((1, 2), (0, 2), (0, 1))]
            lo, hi = min(int(u.min()) for u in use), max(int(u.max()) for u in use)
            F = tri_dense(C)
            lam = int(F.max())
            eig = bool((F == lam * C).all())
            if 8 * n <= 70000:
                cells, same, mult, sgn, back = check_64(C)
            else:
                cells, same, mult, sgn, back = 8 * n, "not computed", "not computed", "not computed", "not computed"
            rows.append((t, h, n, 8 * n, "%.6f" % (8 * n / 64 ** 3), lo, hi, eig, lam, same, mult, sgn, back))
            txt.append(f"{t} {h} | {n:5d} | {8 * n:6d} | {8 * n / 64 ** 3:.6f} | {lo}..{hi} | {eig}, {lam} | {same}, {mult}, {sgn}, {back}")
            print(txt[-1], flush=True)
    OUT.parent.mkdir(exist_ok=True)
    pathlib.Path(str(OUT) + ".txt").write_text("\n".join(txt) + "\n", encoding="utf-8")
    with open(str(OUT) + ".tsv", "w", encoding="utf-8") as f:
        f.write("t\th\tarrays\tcells\tfill_of_64_cubed\tuses_per_pair_min\tuses_per_pair_max\ttri_C_equals_lambda_C\tlambda\tcheck_64_same_cells\tcheck_64_multiplier\tcheck_64_sign_is_tri_of_array_1\tcheck_64_back_to_T_after_2_steps\n")
        for r in rows:
            f.write("\t".join(str(x) for x in r) + "\n")


if __name__ == "__main__":
    main()
