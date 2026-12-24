#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""付け替えの向きが減る位相と、exact_2 の付け替えの条件が決まらない位相を、分数で求める。2026-12-24
V(φ): 付け替えの生成子 140 個（基底 128、板 10、位相 1、大きさ 1）が粒 P(φ) を動かす向き。J(φ): 1 歩の 1 次の式。
1 恒等式（u = e^{iφ} の多項式、厳密）: J(φ) V(φ) = V(3φ) M(φ)。M は逆を持つ（基底の生成子は 1 歩の基底の回転 q(φ) と並べ替えで移り、板は板 0 の符号だけ、位相は 3 倍に、基底の回転 q(φ) が位相で動く分の基底の生成子を足したもの、大きさは 3 倍。上三角の形なので逆を持つ）。
  したがって、条件に使う J(φ) V(φ) の階数は、V の 3φ での階数に等しい。
2 V^T V + NN（NN はどの位相でも P を動かさない 4 組）の行列式は、w = e^{4iφ} の多項式。つながった組ごとに、行列式 = 定数 × (sin 8φ)^(2m) を、次数より多い個数の有理点で確かめる（点の数が次数の上限より多いので、恒等式の証明になる）。
3 したがって、付け替えの向きが減るのは sin 8φ = 0 のときだけ、exact_2 の条件が決まらないのは sin 24φ = 0 のときだけ。exact_lib の冒頭と exact_2 の説明にある「sin 4φ = 0 のときだけ」は誤りで、正しくは sin 8φ = 0。
出力: runs/exact_one_pair_20261224/phases_where_the_frame_is_not_determined.txt
"""
import importlib, time
from collections import defaultdict
from fractions import Fraction as Q
L = importlib.import_module("exact_lib_one_pair_fixed_point_20261224"); X1 = L.X1; C = X1.C; NP, N, NPAR = L.NP, L.N, L.NPAR; TXT = []; T0 = time.time()


def say(s): TXT.append(s); print(s, f"({time.time() - T0:.0f} s)", flush=True)


def identity(V, J):
    col = defaultdict(list)
    for (i, j), p in J.items(): col[j].append((i, p))
    ix = {p: n for n, p in enumerate(L.PAR)}; m = len(L.PAR); V3 = [{s: {3 * h: c for h, c in p.items()} for s, p in v.items()} for v in V]; inv = {n: o for o, n in X1.new.items()}
    def lin(a, b): return X1.padd(a, b)
    def scale(v, p): return {s: X1.pmul(x, p) for s, x in v.items()}
    for n, v in enumerate(V):
        left = {}
        for s, p in v.items():
            for i, a in col[s]: left[i] = lin(left.get(i, {}), X1.pmul(a, p))
        left = {k: p for k, p in left.items() if p}; M = {}
        if n < m:                                                    # 基底: X -> q X q^T、並べ替え
            Y = X1.mmul(X1.mmul(X1.q, {L.PAR[n]: X1.one}), X1.qt); M = {(X1.new[a], X1.new[b]): p for (a, b), p in Y.items()}; assert all(k in ix for k in M), "an excluded generator appears"; M = {ix[k]: p for k, p in M.items()}
        elif n < m + len(L.IU): i, j = L.IU[n - m]; M = {n: {0: C(-1 if 0 in (i, j) else 1)}}
        elif n == NPAR - 2:                                          # 位相: 3 倍と、基底の回転 q(φ) = rot(8φ) も位相で動く分（θ = 4φ で微分すると 2 R_i）
            M = {ix[X1.new[i], X1.new[j]]: {0: C(-2 * s)} for (i, j), s in X1.RI.items()}; M[n] = {0: C(3)}
        else: M = {n: {0: C(3)}}
        right = {}
        for k, p in M.items():
            for s, x in scale(V3[k], p).items(): right[s] = lin(right.get(s, {}), x)
        right = {k: p for k, p in right.items() if p}; assert left == right, (n, len(left), len(right))


def det(A):
    A = [r[:] for r in A]; n = len(A); d = Q(1)
    for i in range(n):
        p = next((r for r in range(i, n) if A[r][i]), None)
        if p is None: return Q(0)
        if p != i: A[i], A[p] = A[p], A[i]; d = -d
        d *= A[i][i]
        for r in range(i + 1, n):
            if A[r][i]:
                f = A[r][i] / A[i][i]; A[r] = [x - f * y if y else x for x, y in zip(A[r], A[i])]
    return d


def main():
    V = L.generators(); null = L.null_of_generators(V); identity(V, X1.first_order_map()); say("1 J(phi) V(phi) = V(3 phi) M(phi): identity in u for every generator, exact; so the rank of J V at phi is the rank of V at 3 phi")
    par = list(range(NPAR))
    def find(x):
        while par[x] != x: x = par[x]
        return x
    own = {}
    for n, v in enumerate(V):
        for s in v: par[find(n)] = find(own.setdefault(s, n))
    for v in null:
        k = list(v)
        for a in k: par[find(a)] = find(k[0])
    G = defaultdict(list)
    for n in range(NPAR): G[find(n)].append(n)
    assert all(h % 4 == 0 for v in V for p in v.values() for h in p); W = [{s: {h // 4: c for h, c in p.items()} for s, p in v.items()} for v in V]; top = max(abs(h) for v in W for p in v.values() for h in p); assert top == 1

    def gram(g, z):
        A = [[Q(0)] * len(g) for _ in g]; at = []
        for n in g:
            r = {}
            for s, p in W[n].items():
                c = X1._at(p, z); assert c.b == 0; r[s] = c.a
            at.append(r)
        for a, x in enumerate(at):
            for b, y in enumerate(at):
                if b <= a: A[a][b] = A[b][a] = sum((c * y[s] for s, c in x.items() if s in y), Q(0)) + sum((v.get(g[a], 0) * v.get(g[b], 0) for v in null), Q(0))
        return A
    pt = lambda t: ((1 - t * t) / (1 + t * t), 2 * t / (1 + t * t)); total = 0
    say(f"2 {len(G)} separate groups of generators, sizes {sorted(map(len, G.values()))}; {len(null)} combinations never move the pair")
    kinds = defaultdict(int)
    for g in G.values():
        need = 4 * len(g) + 2; pts = [pt(Q(k, 7)) for k in range(1, need + 8) if k != 7][:need]; d = [det(gram(g, z)) for z in pts]; s2 = [2 * z[0] * z[1] for z in pts]; assert all(d) and all(s2)
        m = next((m for m in range(0, len(g) + 1) if all(x * s2[0] ** (2 * m) == d[0] * y ** (2 * m) for x, y in zip(d, s2))), None); assert m is not None, (len(g), "the determinant is not of this form"); total += m; kinds[len(g), m] += 1
        lost = [len(g) - X1_rank(gram(g, z)) for z in ((Q(1), Q(0)), (Q(0), Q(1)), (Q(-1), Q(0)), (Q(0), Q(-1)))] if m else [0] * 4; kinds["lost", tuple(lost)] += 1
    say("  determinant of every group = constant x (sin 8phi)^(2m), proved at more rational points than its degree: " + ", ".join(f"{v} groups of size {k[0]} with m = {k[1]}" for k, v in kinds.items() if k[0] != "lost"))
    lost = [sum(k[1][i] * v for k, v in kinds.items() if k[0] == "lost") for i in range(4)]; say(f"  directions lost at 4phi = 0, 90, 180, 270 degrees, exact: {lost}; nowhere else")
    say("3 so the condition used in exact_2 is not determined exactly where sin 24phi = 0, that is where the next phase 3phi has sin(8 x 3phi) = 0"); (L.H / "runs/exact_one_pair_20261224/phases_where_the_frame_is_not_determined.txt").write_text("\n".join(TXT) + "\n")


def X1_rank(A):
    A = [r[:] for r in A]; r = 0; n = len(A)
    for c in range(n):
        p = next((i for i in range(r, n) if A[i][c]), None)
        if p is None: continue
        A[r], A[p] = A[p], A[r]
        for i in range(r + 1, n):
            if A[i][c]: f = A[i][c] / A[r][c]; A[i] = [x - f * y for x, y in zip(A[i], A[r])]
        r += 1
    return r


if __name__ == "__main__": main()
