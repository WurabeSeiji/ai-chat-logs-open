#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""粒 1 つの乱れの 1 次の写像 J(φ) で、1 歩ごとに受け継がれる向き E(φ) と、それを読む式 F(φ) を、分数のまま（ガウスの有理数 Q(i)）厳密に求める。2026-12-24
置き方（倍精度のプログラム analysis_one_pair_second_order_averaged_… と同じ。式を書き直し、分数で作る）:
  板 5 枚 × 12 × 12 = 720 席。粒 P(φ): 板 0 = L0、板 1 = L1（席 0..3 → 4..7）、板 2 = L2 R(θ)、板 3 = L3 R(θ)（席 4..7 → 0..3）、θ = 4φ、R(θ) = cos θ + sin θ・R_i。L, R は四元数の左右の掛け算（整数の行列）。
  1 歩: Tri(T)_j = Σ_p T_p T_j T_p。その後に基底の回転 R(2θ)（席 0..3）、位置の入れ替え、板 0 の符号を施し、2 で割る。すると P(φ) → P(3φ)。J(φ) はその 1 次の項。
  u = e^{iφ} と書くと、J は u の多項式（負のべきも含む）で、係数は Q(i)。
求めるもの:
  E: J(φ) E(φ) = E(3φ) λ、E(φ) = Σ_k e_k u^k（|k| <= K）。λ = 1, -1, 3。
  F: F(3φ) J(φ) = λ F(φ)、F(φ) = Σ_k f_k u^k。
  F(φ) E(φ) は、λ が同じ組では φ によらない定数になる（G(3φ) = G(φ) となる多項式は定数だけ）。この定数の行列が正則な組の座標は、どの位相でも境を決めずに読める。
証明すること（すべて Q(i) の中での等号。丸めは無い）:
  (1) P(φ) → P(3φ)。 (2) E, F の式が u の恒等式として成り立つ。 (3) J の階数が 240 以下で、独立な E が 240 個あれば、受け継がれる向きはそれで全部。
出力: runs/exact_one_pair_20261224/first_order_basis.json.gz（E, F の係数を分数で）、first_order_summary.txt
"""
import gzip, itertools, json, pathlib, sys, time
from collections import defaultdict
from fractions import Fraction as Q
H = pathlib.Path(__file__).resolve().parent; OUT = H / "runs/exact_one_pair_20261224"; NP, N, D, TXT = 5, 12, 720, []; PRIME = 2 ** 61 - 31      # 素数、4 で割った余り 1（-1 の平方根がある）


def say(s):
    TXT.append(s); print(s, flush=True)


class C:
    """ガウスの有理数 a + b i"""
    __slots__ = ("a", "b")

    def __init__(s, a, b=0):
        s.a, s.b = Q(a), Q(b)

    def __add__(s, o): return C(s.a + o.a, s.b + o.b)
    def __sub__(s, o): return C(s.a - o.a, s.b - o.b)
    def __mul__(s, o): return C(s.a * o.a - s.b * o.b, s.a * o.b + s.b * o.a)
    def __neg__(s): return C(-s.a, -s.b)
    def inv(s): n = s.a * s.a + s.b * s.b; return C(s.a / n, -s.b / n)
    def __bool__(s): return bool(s.a or s.b)
    def __eq__(s, o): return s.a == o.a and s.b == o.b


# u の多項式: {べき: C}。行列: {(行, 列): 多項式}
def padd(p, q):
    r = dict(p)
    for k, v in q.items():
        w = r.get(k, C(0)) + v
        if w: r[k] = w
        else: r.pop(k, None)
    return r


def pmul(p, q):
    r = {}
    for a, x in p.items():
        for b, y in q.items():
            w = r.get(a + b, C(0)) + x * y
            if w: r[a + b] = w
            else: r.pop(a + b, None)
    return r


def mmul(A, B):
    row = defaultdict(list)
    for (i, j), v in B.items(): row[i].append((j, v))
    r = {}
    for (i, k), v in A.items():
        for j, w in row.get(k, ()):
            x = padd(r.get((i, j), {}), pmul(v, w))
            if x: r[i, j] = x
            else: r.pop((i, j), None)
    return r


def qm(a, b): return (a[0]*b[0]-a[1]*b[1]-a[2]*b[2]-a[3]*b[3], a[0]*b[1]+a[1]*b[0]+a[2]*b[3]-a[3]*b[2], a[0]*b[2]-a[1]*b[3]+a[2]*b[0]+a[3]*b[1], a[0]*b[3]+a[1]*b[2]-a[2]*b[1]+a[3]*b[0])


UN = [tuple(int(i == j) for j in range(4)) for i in range(4)]; one = {0: C(1)}
LM = [{(r, c): {0: C(qm(UN[a], UN[c])[r])} for c in range(4) for r in range(4) if qm(UN[a], UN[c])[r]} for a in range(4)]; RI = {(r, c): qm(UN[c], UN[1])[r] for c in range(4) for r in range(4) if qm(UN[c], UN[1])[r]}


def rot(m):
    """cos(mφ) + sin(mφ) R_i"""
    r = {(i, i): {m: C(Q(1, 2)), -m: C(Q(1, 2))} for i in range(4)}
    for (i, j), s in RI.items(): r[i, j] = {m: C(0, Q(-s, 2)), -m: C(0, Q(s, 2))}
    return r


def pair(k=1):
    """P(kφ): 板ごとの 12×12"""
    put = lambda M, a, b: {(i + a, j + b): v for (i, j), v in M.items()}; g = rot(4 * k); return [put(LM[0], 0, 4), put(LM[1], 0, 4), put(mmul(LM[2], g), 4, 0), put(mmul(LM[3], g), 4, 0), {}]


PERM = [4, 5, 6, 7, 0, 1, 2, 3, 8, 9, 10, 11]; q = rot(8); q = {**q, **{(i, i): one for i in range(4, N)}}; qt = {(j, i): v for (i, j), v in q.items()}; new = {o: n for n, o in enumerate(PERM)}


def post(X):
    """基底の回転、位置の入れ替え、板 0 の符号、1/2"""
    r = []
    for p, M in enumerate(X):
        Y = mmul(mmul(q, M), qt); s = C(Q(-1 if p == 0 else 1, 2)); r.append({(new[i], new[j]): {k: v * s for k, v in w.items()} for (i, j), w in Y.items()})
    return r


def madd(A, B):
    r = dict(A)
    for k, v in B.items():
        w = padd(r.get(k, {}), v)
        if w: r[k] = w
        else: r.pop(k, None)
    return r


def first_order_map():
    """J を {(出る席, 入る席): 多項式} で。入る席 (p, a, b) が 1 の乱れ x の、Σ_p (x_p P_j P_p + P_p x_j P_p + P_p P_j x_p)"""
    P = pair(); PP = [[mmul(P[a], P[b]) for b in range(NP)] for a in range(NP)]; J = {}
    for p, a, b in itertools.product(range(NP), range(N), range(N)):
        x = {(a, b): one}; X = [madd(mmul(x, PP[j][p]), mmul(PP[p][j], x)) for j in range(NP)]
        for s in range(NP): X[p] = madd(X[p], mmul(mmul(P[s], x), P[s]))
        for j, M in enumerate(post(X)):
            for (i, k), v in M.items(): J[144 * j + 12 * i + k, 144 * p + 12 * a + b] = v
    return J


def nullspace(rows, nv):
    """疎な行 {列: C} の連立一次方程式の解の基底（既約の階段形）。厳密"""
    piv = {}
    for r in rows:
        r = dict(r)
        while r:
            hit = [c for c in r if c in piv]
            if not hit: break
            for c in hit:
                f = r.pop(c, None)
                if not f: continue
                for k, v in piv[c].items():
                    if k != c:
                        w = r.get(k, C(0)) - f * v
                        if w: r[k] = w
                        else: r.pop(k, None)
        if not r: continue
        c = min(r); t = r[c].inv(); r = {k: v * t for k, v in r.items()}
        for d, s in piv.items():
            if c in s:
                f = s.pop(c)
                for k, v in r.items():
                    if k != c:
                        w = s.get(k, C(0)) - f * v
                        if w: s[k] = w
                        else: s.pop(k, None)
        piv[c] = r
    free = [c for c in range(nv) if c not in piv]; out = {c: {c: C(1)} for c in free}
    for d, s in piv.items():
        for k, v in s.items():
            if k != d: out[k][d] = -v
    return [out[c] for c in free]


def components(J):
    p = list(range(D))
    def find(x):
        while p[x] != x: p[x] = p[p[x]]; x = p[x]
        return x
    for i, j in J: p[find(i)] = find(j)
    g = defaultdict(list)
    for i in range(D): g[find(i)].append(i)
    return list(g.values())


def sections(J, lam, K, dual):
    """E（dual=False）か F（dual=True）を、つながった席の組ごと、k を 4 で割った余りごとに解く"""
    by = defaultdict(list)
    for (i, j), v in J.items(): by[(j if dual else i)].append((i if dual else j, v))
    res = []
    for comp in components(J):
        for cls in ((0,), (2,), (1, 3)):
            ks = [k for k in range(-K, K + 1) if k % 4 in cls]; num = {(k, s): n for n, (k, s) in enumerate((k, s) for k in ks for s in comp)}; eq = defaultdict(dict); L = C(lam)
            for s in comp:
                for o, poly in by.get(s, ()):
                    for h, v in poly.items():
                        for k in ks:
                            m = 3 * k + h if dual else k + h; e = eq[s, m]; n = num[k, o]; w = e.get(n, C(0)) + v
                            if w: e[n] = w
                            else: e.pop(n, None)
                for k in ks:
                    m = k if dual else 3 * k; e = eq[s, m]; n = num[k, s]; w = e.get(n, C(0)) - L
                    if w: e[n] = w
                    else: e.pop(n, None)
            name = {n: x for x, n in num.items()}
            for v in nullspace([e for e in eq.values() if e], len(num)):
                res.append((lam, {name[n]: x for n, x in v.items()}))
    return res


def mod(c, I): return (c.a.numerator * pow(c.a.denominator, -1, PRIME) + I * c.b.numerator * pow(c.b.denominator, -1, PRIME)) % PRIME


def rank_mod(rows):
    """素数を法とした階数（真の階数以下）"""
    piv = {}
    for r in rows:
        r = {k: v % PRIME for k, v in r.items() if v % PRIME}
        while r:
            c = min(r)
            if c not in piv: t = pow(r[c], -1, PRIME); piv[c] = {k: v * t % PRIME for k, v in r.items()}; break
            f = r[c]
            for k, v in piv[c].items():
                w = (r.get(k, 0) - f * v) % PRIME
                if w: r[k] = w
                else: r.pop(k, None)
    return len(piv)


def main(K):
    t0 = time.time(); P = pair(); X = [{} for _ in range(NP)]
    for j in range(NP):
        for p in range(NP): X[j] = madd(X[j], mmul(mmul(P[p], P[j]), P[p]))
    assert post(X) == pair(3); say("1 P(phi) goes to P(3 phi): identity in u, exact")
    J = first_order_map(); hs = sorted({h for v in J.values() for h in v}); den = max(max(c.a.denominator, c.b.denominator) for v in J.values() for c in v.values()); say(f"2 J: {len(J)} entries not zero, powers of u {hs[0]}..{hs[-1]}, largest denominator {den}; {len(components(J))} separate groups of seats; {time.time() - t0:.0f} s"); E, F = [], []
    for lam in (1, -1, 3):
        E += sections(J, lam, K, False); F += sections(J, lam, K, True)
    cnt = lambda L: {lam: sum(x[0] == lam for x in L) for lam in (1, -1, 3)}; say(f"3 powers |k| <= {K}: E {len(E)} {cnt(E)}, F {len(F)} {cnt(F)}; {time.time() - t0:.0f} s")
    # (2) 恒等式の確かめ直し（連立方程式を解くのとは別の道: 多項式の掛け算で J E - E(3) λ, F(3) J - λ F を作る）
    col, row = defaultdict(list), defaultdict(list)
    for (i, j), v in J.items(): col[j].append((i, v)); row[i].append((j, v))
    def off(lam, x, dual):
        r, L = {}, C(lam)
        for (k, s), c in x.items():
            for o, v in (row if dual else col)[s]:
                for h, w in v.items(): key = (o, (3 * k if dual else k) + h); r[key] = r.get(key, C(0)) + w * c
            key = (s, k if dual else 3 * k); r[key] = r.get(key, C(0)) - L * c
        return any(r.values())
    assert not any(off(l, x, False) for l, x in E) and not any(off(l, x, True) for l, x in F); say(f"4 J(phi) E(phi) = lambda E(3 phi) for all {len(E)}, F(3 phi) J(phi) = lambda F(phi) for all {len(F)}: identities in u, checked again by multiplying out; {time.time() - t0:.0f} s")
    # (3) 有理点 u = (3 + 4i)/5 などで、法 PRIME の階数（真の階数以下）と、J を 1 回・2 回かけた階数の上限
    I = pow(next(g for g in range(2, 50) if pow(g, (PRIME - 1) // 2, PRIME) == PRIME - 1), (PRIME - 1) // 4, PRIME) if PRIME % 4 == 1 else None; assert I and I * I % PRIME == PRIME - 1
    u0 = (3 + 4 * I) * pow(5, -1, PRIME) % PRIME; val = lambda x, u: _val(x, u, I); r_e = rank_mod([val(x, u0) for _, x in E])
    ev = lambda u: {k: sum(mod(c, I) * pow(u, h, PRIME) for h, c in v.items()) % PRIME for k, v in J.items()}
    def matrows(M):
        r = defaultdict(dict)
        for (i, j), v in M.items(): r[i][j] = v
        return list(r.values())
    r_j = rank_mod(matrows(ev(u0))); say(f"5 at u = (3+4i)/5: the {len(E)} directions E are independent (rank {r_e}); rank of J there {r_j}")
    # 向き E(φ) は独立で、J E = E(3φ) λ だから、J の階数は 240 以上。J の階数の上限は、独立な核の向きを数えて示す
    ker = nullspace([{j: ce for j, ce in ((j, _at(v, (Q(3, 5), Q(4, 5)))) for j, v in row[i]) if ce} for i in range(D) if row[i]], D); say(f"  directions sent to zero there, exact fractions: {len(ker)}; {len(ker)} + {r_e} = {len(ker) + r_e} of {D}"); assert r_e == len(E) == D - len(ker) == r_j
    # (4) 付け替え（基底 144、板 10）と、位相・大きさ。F のうち、付け替えを全部 0 と読むもの = 形の変化だけを読む座標
    P = pair(); gauge = []
    for a, b in itertools.product(range(N), range(N)):
        x = {(a, b): one}; m = {(i, j): {k: -v for k, v in w.items()} for (i, j), w in x.items()}; gauge.append([madd(mmul(x, M), mmul(M, m)) for M in P])
    for i in range(NP):
        for j in range(i):
            g = [{} for _ in range(NP)]; g[i] = P[j]; g[j] = {k: {h: -c for h, c in v.items()} for k, v in P[i].items()}; gauge.append(g)
    gv = [{(h, 144 * j + 12 * i + k): c for j, M in enumerate(g) for (i, k), v in M.items() for h, c in v.items()} for g in gauge]; r_g = rank_mod([val({k: v for k, v in x.items()}, u0) for x in gv if x]); r_ge = rank_mod([val(x, u0) for x in gv if x] + [val(x, u0) for _, x in E]); both = [_poly(x) for _, x in E] + [_poly(x) for x in gv if x]; z = (Q(3, 5), Q(4, 5)); rows = defaultdict(dict)
    for n, x in enumerate(both):
        for j, p in x.items():
            c = _at(p, z)
            if c: rows[j][n] = c
    r_all = len(both) - len(nullspace(list(rows.values()), len(both))); say(f"6 at the same point: changes of basis and mixing of plates have rank {r_g}; together with E the rank stays {r_all} (exact fractions), so they lie inside the span of E"); assert r_all == len(E) == r_ge
    byseat = _seat; gs = [byseat(x) for x in gv]; red = []
    for lam in (1, -1):
        Fl = [x for l, x in F if l == lam]; fs = [byseat(x) for x in Fl]; eqs = defaultdict(dict)
        for n, a in enumerate(fs):
            for m, g in enumerate(gs):
                for s in a.keys() & g.keys():
                    for k, c in a[s]:
                        for h, w in g[s]: e = eqs[m, k + h]; e[n] = e.get(n, C(0)) + c * w
        for v in nullspace([{k: c for k, c in e.items() if c} for e in eqs.values()], len(Fl)):
            x = {}
            for n, t in v.items():
                for k, c in Fl[n].items(): x[k] = x.get(k, C(0)) + t * c
            red.append((lam, {k: c for k, c in x.items() if c}))
    say(f"7 readings F that give zero on all of them, at every phase: {len(red)} {cnt(red)}; {time.time() - t0:.0f} s")
    # (5) F(φ) E(φ) は φ によらない定数。形の変化を読む座標 F_red と、F_red E_red = 1 となる E_red
    pairing = []
    for lf, a in red:
        A = byseat(a); r = {}
        for m, (le, x) in enumerate(E):
            X = _seat(x); p = {}
            for s in A.keys() & X.keys():
                for k, c in A[s]:
                    for h, w in X[s]: p[k + h] = p.get(k + h, C(0)) + c * w
            p = {k: c for k, c in p.items() if c}; assert set(p) <= {0} and (not p or le == lf), "pairing is not constant"
            if p: r[m] = p[0]
        pairing.append(r)
    E_red = _dual(pairing, E, red); say(f"8 F_red(phi) E(phi) does not depend on the phase, and is zero between different factors: exact. E_red chosen so that F_red E_red = 1: {len(E_red)} directions. These coordinates need no division that depends on the phase, and no cut-off; {time.time() - t0:.0f} s"); assert len(red) == len(E_red)
    OUT.mkdir(parents=True, exist_ok=True); enc = lambda L: [[l, [[k, s, str(c.a), str(c.b)] for (k, s), c in sorted(x.items())]] for l, x in L]
    with gzip.GzipFile(OUT / "first_order_basis.json.gz", "wb", mtime=0) as g: g.write(json.dumps(dict(format="[factor, [[power k of u, seat 144 j + 12 i + k, real part, imaginary part], ...]]", E=enc(E), F=enc(F), F_red=enc(red), E_red=enc(E_red))).encode())
    (OUT / "first_order_summary.txt").write_text("\n".join(TXT) + "\n")


def _val(x, u, I):
    r = {}
    for (k, s), c in x.items(): r[s] = (r.get(s, 0) + mod(c, I) * pow(u, k, PRIME)) % PRIME
    return r


def _at(p, z):
    """多項式 p の u = z（単位円の上の有理点）での値。厳密"""
    w, r = C(*z), C(0); inv = C(z[0], -z[1])
    for h, c in p.items():
        t = c
        for _ in range(abs(h)): t = t * (w if h > 0 else inv)
        r = r + t
    return r


def _poly(x):
    r = defaultdict(dict)
    for (k, s), c in x.items(): r[s][k] = c
    return r


def _seat(x):
    r = defaultdict(list)
    for (k, s), c in x.items(): r[s].append((k, c))
    return r


def _dual(G, E, red):
    """G (104 × 240) の行を基本変形し、G S = 1 となる S（列の選び方は、左から最初に独立な列）で E_red = E S"""
    m = len(G); rows = [dict(r, **{}) for r in G]; T = [{i: C(1)} for i in range(m)]; piv = []
    for i in range(m):
        for p, c in piv:
            f = rows[i].get(c)
            if f:
                for R in (rows, T):
                    for k, v in R[p].items():
                        w = R[i].get(k, C(0)) - f * v
                        if w: R[i][k] = w
                        else: R[i].pop(k, None)
        c = min(rows[i]); t = rows[i][c].inv(); rows[i] = {k: v * t for k, v in rows[i].items()}; T[i] = {k: v * t for k, v in T[i].items()}
        for p, _ in piv:
            f = rows[p].get(c)
            if f:
                for R in (rows, T):
                    for k, v in R[i].items():
                        w = R[p].get(k, C(0)) - f * v
                        if w: R[p][k] = w
                        else: R[p].pop(k, None)
        piv.append((i, c))
    out = [{} for _ in range(m)]
    for p, c in piv:
        for j, t in T[p].items():
            for k, v in E[c][1].items(): out[j][k] = out[j].get(k, C(0)) + t * v
    return [(red[j][0], {k: v for k, v in x.items() if v}) for j, x in enumerate(out)]


if __name__ == "__main__":
    main(int(sys.argv[1]) if len(sys.argv) > 1 else 9)
