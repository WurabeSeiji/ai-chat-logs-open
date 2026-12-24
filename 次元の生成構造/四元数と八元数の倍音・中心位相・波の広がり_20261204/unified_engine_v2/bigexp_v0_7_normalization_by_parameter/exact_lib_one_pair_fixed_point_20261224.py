#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""粒 1 つの乱れの式を多倍長で扱う部品。exact_2（走行の読出し）と exact_3（2 次の式）が使う。2026-12-24
数の持ち方: 整数 × 2^-B の固定小数点（Python の整数。B は 1 つの計算の中で一定）。浮動小数点は、表に書き出すときだけに使う。
座標:
  S = P(φ) + x（板 5 × 12 × 12 = 720 席）。1 歩は S -> post_φ(Tri(S)) / 2。x について 1 次 J(φ) x、2 次 q(φ; x)、3 次 k(φ; x) の和で、それより先の項は無い。
  E_red(φ), F_red(φ): exact_1 が分数で求めた、形の変化 104 個の向きと読む式。c = F_red(φ) x。
付け替えの決め方（合わせる数・捨てる境は無い）:
  付け替え = 基底 g（i と k に互いに逆）、板の回転 o、大きさ s、位相 φ。どれも Tri と交換するか、Tri の後の式が厳密に分かっている。
  条件: J(φ) x = E_red(3φ) Λ F_red(φ) x。すなわち x は、形の変化の向き E_red と、次の 1 歩で 0 になる向きだけから成り、付け替え・位相・大きさの向きを含まない。
  この条件は 1 次の式で保たれる（J E_red = E_red(3φ) Λ）。だから x の付け替えの成分は、毎歩、乱れの 2 次以上の量だけ直せばよい。
  付け替えの生成子のうち、P(φ) をどの位相でも動かさない組（席 8..11 の基底 16 と、ほかに 4）は分数で求め、動かさない。残り 136 は sin 4φ = 0 のときだけ 134 に減る。
"""
import gzip, importlib, itertools, json, pathlib
from collections import defaultdict
from fractions import Fraction as Q
import numpy as np
X1 = importlib.import_module("exact_1_first_order_directions_of_one_pair_rational_20261224"); H = X1.H; NP, N, D = X1.NP, X1.N, X1.D; BASIS = H / "runs/exact_one_pair_20261224/first_order_basis.json.gz"; PERM = X1.PERM
PAR = [(a, b) for a in range(N) for b in range(N) if not (a >= 8 and b >= 8)]; IU = [(i, j) for i in range(NP) for j in range(i)]; NPAR = len(PAR) + len(IU) + 2       # 128 + 10 + 位相 + 大きさ


def generators():
    """付け替えの生成子が P(φ) を動かす向き（u の多項式、分数）。順: 基底 128、板 10、位相（θ = 4φ で微分）、大きさ"""
    P = X1.pair(); flat = lambda g: {144 * j + 12 * i + k: v for j, M in enumerate(g) for (i, k), v in M.items() if v}; neg = lambda M: {s: {h: -c for h, c in v.items()} for s, v in M.items()}; out = []
    for a, b in PAR:
        x = {(a, b): X1.one}; out.append(flat([X1.madd(X1.mmul(x, M), neg(X1.mmul(M, x))) for M in P]))
    for i, j in IU:
        g = [{} for _ in range(NP)]; g[i] = P[j]; g[j] = neg(P[i]); out.append(flat(g))
    out.append({s: {h: c * X1.C(0, Q(h, 4)) for h, c in v.items() if h} for s, v in flat(P).items() if any(v)}); out.append(flat(P)); return out


def null_of_generators(V):
    """どの位相でも P(φ) を動かさない組。係数ごとの連立一次方程式を分数で解く（位相によらない組だけが出る）"""
    eq = defaultdict(dict)
    for n, v in enumerate(V):
        for s, p in v.items():
            for h, c in p.items(): eq[s, h][n] = c
    r = X1.nullspace(list(eq.values()), len(V)); assert all(c.b == 0 for v in r for c in v.values()); return [{n: c.a for n, c in v.items()} for v in r]


class Lib:
    def __init__(s, B):
        import mpmath
        s.mp = mpmath.mp.clone() if hasattr(mpmath.mp, "clone") else mpmath.MPContext(); s.mp.prec = B + 64; s.B = B; s.one = 1 << B; s.pi2 = s.fix(2 * s.mp.pi); fq = s.fq
        z = json.loads(gzip.open(BASIS).read()); J = X1.first_order_map()
        s.J = s.poly([(i, j, h, c.a, c.b) for (i, j), v in J.items() for h, c in v.items()]); s.F = s.poly([(m, seat, k, Q(a), Q(b)) for m, (l, v) in enumerate(z["F_red"]) for k, seat, a, b in v]); s.E = s.poly([(seat, m, k, Q(a), Q(b)) for m, (l, v) in enumerate(z["E_red"]) for k, seat, a, b in v])
        s.lam = np.array([l for l, _ in z["F_red"]], object); assert list(s.lam) == [l for l, _ in z["E_red"]]; s.M = len(s.lam)
        V = generators(); s.V = s.poly([(seat, n, h, c.a, c.b) for n, v in enumerate(V) for seat, p in v.items() for h, c in p.items()]); null = null_of_generators(V); assert len(null) == 4, len(null)
        s.NN = np.zeros((NPAR, NPAR), object)
        for v in null:
            for a, x in v.items():
                for b, y in v.items(): s.NN[a, b] += fq(x * y)
        Jn = defaultdict(set)
        for i, j in J: Jn[j].add(i)
        cols = [set(v) for v in V]; colw = [set().union(*[Jn[t] for t in v]) if v else set() for v in V]; s.gV, s.gW = s.groups(cols), s.groups(colw)
        s.phi0 = s.fix(s.mp.atan(s.mp.mpf(4) / 3) / 4); s.L = [np.array([[0] * 4 for _ in range(4)], object) for _ in range(4)]; s.Ri = np.zeros((4, 4), object)
        for a in range(4):
            for (i, j), v in X1.LM[a].items(): s.L[a][i, j] = int(v[0].a)
        for (i, j), v in X1.RI.items(): s.Ri[i, j] = int(v)

    def fix(s, x): return int(s.mp.nint(s.mp.ldexp(s.mp.mpf(x), s.B)))
    def fq(s, q): q = Q(q); return (2 * (q.numerator << s.B) + q.denominator) // (2 * q.denominator)
    def fl(s, x): return float(s.mp.ldexp(s.mp.mpf(int(x)), -s.B))
    def mul(s, a, b): return (a * b) >> s.B
    def dot(s, a, b): return np.dot(a, b) >> s.B

    def poly(s, T):
        """疎な行列。要素は u の多項式。行の順に並べ、(行, 列) ごとに足す"""
        T = sorted(T); keys = []; st = []
        for n, t in enumerate(T):
            if not keys or keys[-1] != (t[0], t[1]): keys.append((t[0], t[1])); st.append(n)
        r = np.array([k[0] for k in keys]); rs = np.flatnonzero(np.r_[True, r[1:] != r[:-1]])
        return dict(k=np.array([t[2] for t in T]), a=np.array([s.fq(t[3]) for t in T], object), b=np.array([s.fq(t[4]) for t in T], object), st=np.array(st), r=r, c=np.array([k[1] for k in keys]), rs=rs, ru=r[rs])

    def trig(s, f):
        """cos kφ, sin kφ（k = -40..40）"""
        c, d = s.mp.cos_sin(s.mp.ldexp(s.mp.mpf(int(f)), -s.B)); c, d = s.fix(c), s.fix(d); C, S = [s.one], [0]
        for _ in range(40): C.append((C[-1] * c - S[-1] * d) >> s.B); S.append((S[-1] * c + C[-2] * d) >> s.B)
        return np.array(C + C[:0:-1], object), np.array(S + [-x for x in S[:0:-1]], object)          # 負の k は後ろから

    def at(s, p, t, imag=True):
        C, S = t[0][p["k"]], t[1][p["k"]]; re = np.add.reduceat(p["a"] * C - p["b"] * S, p["st"]) >> s.B; return (re, np.add.reduceat(p["a"] * S + p["b"] * C, p["st"]) >> s.B) if imag else (re, None)

    def app(s, p, v, x, n):
        """(p の値 v) × x。n は行の数"""
        o = np.zeros(n, object); o[p["ru"]] = np.add.reduceat(v * x[p["c"]], p["rs"]) >> s.B; return o

    # 粒と 1 歩
    def pair(s, t):
        g = np.array([[int(i == j) for j in range(4)] for i in range(4)], object) * t[0][4] + s.Ri * t[1][4]; P = np.zeros((NP, N, N), object); P[0, 0:4, 4:8], P[1, 0:4, 4:8] = s.L[0] * s.one, s.L[1] * s.one; P[2, 4:8, 0:4], P[3, 4:8, 0:4] = np.dot(s.L[2], g), np.dot(s.L[3], g); return P

    def tri(s, *terms):
        """Σ_p A_p B_j C_p の和（terms は (A, B, C) の並び）"""
        o = np.zeros((NP, N, N), object)
        for A, B_, C in terms:
            for j in range(NP):
                for p in range(NP): o[j] = o[j] + np.dot(np.dot(A[p], B_[j]) >> s.B, C[p])
        return o >> s.B

    def frame(s, t):
        q = np.array([[int(i == j) for j in range(N)] for i in range(N)], object) * s.one; q[0:4, 0:4] = np.array([[int(i == j) for j in range(4)] for i in range(4)], object) * t[0][8] + s.Ri * t[1][8]; return q[PERM]

    def post(s, Y, t):
        q = s.frame(t); o = np.array([s.dot(s.dot(q, M), q.T) for M in Y]); o[0] = -o[0]; return o >> 1

    # 付け替え
    def groups(s, cols):
        """たがいにつながった未知数の組（席を共有する列と、動かさない組 NN でつながるもの）"""
        p = list(range(NPAR))
        def find(x):
            while p[x] != x: x = p[x]
            return x
        seat = {}
        for n, c in enumerate(cols):
            for t in c: p[find(n)] = find(seat.setdefault(t, n))
        for a, b in zip(*np.nonzero(s.NN)): p[find(a)] = find(b)
        g = defaultdict(list)
        for n in range(NPAR): g[find(n)].append(n)
        return list(g.values())

    def dense(s, p, v, m): o = np.zeros((D, m), object); o[p["r"], p["c"]] = v; return o

    def factor(s, W, groups):
        """(W^T W + NN) を組ごとに L D L^T に分ける"""
        out = []
        for g in groups:
            w = W[:, g]; w = w[np.any(w != 0, axis=1)]; A = s.dot(w.T, w) + s.NN[np.ix_(g, g)]; n = len(g); L = A.copy()
            for i in range(n):
                d = L[i, i]; assert d > 0, "a direction has been lost"
                r = np.array([(x << s.B) // d for x in L[i + 1:, i]], object)
                for a in range(i + 1, n):
                    if r[a - i - 1]: L[a, i + 1:] = L[a, i + 1:] - ((r[a - i - 1] * L[i, i + 1:]) >> s.B)
                L[i + 1:, i] = r
            out.append((g, L))
        return out

    def solve(s, fac, b):
        o = np.zeros(NPAR, object)
        for g, L in fac:
            y = b[g].copy(); n = len(g)
            for i in range(n): y[i + 1:] = y[i + 1:] - ((L[i + 1:, i] * y[i]) >> s.B)
            for i in range(n - 1, -1, -1): y[i] = (y[i] << s.B) // L[i, i] - ((int(np.dot(L[i + 1:, i], y[i + 1:])) if i + 1 < n else 0) >> s.B)
            o[g] = y
        return o

    def exp(s, X):
        n = len(X); r = np.array([[int(i == j) for j in range(n)] for i in range(n)], object) * s.one; t = r.copy(); k = 0
        while np.any(t):
            k += 1; t = s.dot(t, X); t = np.array([[int(v) // k if v >= 0 else -(-int(v) // k) for v in row] for row in t], object); r = r + t
            assert k < 400
        return r

    def rest_solver(s, t):
        """x から、付け替え・位相・大きさの向きを最小二乗で除いた残りの大きさ ÷ |P|（|P| = 4）を返す関数"""
        W = s.dense(s.V, s.at(s.V, t, False)[0], NPAR); fac = s.factor(W, s.gV)
        def rest(x):
            r = x - s.dot(W, s.solve(fac, s.dot(W.T, x))); return s.fl(s.fix(s.mp.sqrt(s.mp.ldexp(s.mp.mpf(int(np.dot(r, r))), -2 * s.B)) / 4))
        return rest

    def read_c(s, x, t): a, b = s.at(s.F, t); return s.app(s.F, a, x, s.M), s.app(s.F, b, x, s.M)

    def from_c(s, c, t):
        a, b = s.at(s.E, t); re = s.app(s.E, a, c[0], D) - s.app(s.E, b, c[1], D); im = s.app(s.E, a, c[1], D) + s.app(s.E, b, c[0], D); return re, int(max(abs(im)))

    def quad(s, x, P): return s.tri((x, x, P), (x, P, x), (P, x, x))
