#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""2×2×2（スカスカ N=8、正規化なし）の 1 歩の厳密な式と、小さい値の 1 歩の倍率。省く成分・補う歩・倍精度の計算は無い。2026-12-23
（同じ日の readout_growth_per_step_seeded_2x2x2_…py は、保存の無い歩を倍精度で補い、式の一部の成分を省いていた。そのやり直し）
使う状態: runs/sparse_n8_2x2x2_every_step_20261223 の 0..100 歩（正式なエンジン、512 ビット、全部の歩を保存）。
1 式の証明（sympy の多項式の恒等式。例の計算ではない）
   板 j = 0, 1 の 2×2 を M_j = e_j·1 + b_j·J + x_j·Z + y_j·X（J = [[0,1],[−1,0]]、Z = diag(1,−1)、X = [[0,1],[1,0]]）と書く。8 個の値すべてを使う。v_j = (x_j, y_j)。
   E = Σe², B = Σb², V = Σ(x²+y²)、内積は板 j についての和。Tri の 1 歩は
     e' = (E + V − B) e + 2 Σ_v (e·v) v − 2 (e·b) b
     b' = (E − V − B) b + 2 (e·b) e + 2 Σ_v (v·b) v
     v' = (E − V + B) v + 2 (e·v) e + 2 Σ_w (v·w) w − 2 (v·b) b      （w は x, y を動く）
   y = 0 なら y' = 0。e = 0 なら e' = 0。e = 0, y = 0 なら、V と B の割合は 1 歩で変わらない（(V' − B')(V + B) = (V − B)(V' + B')）。
2 走行との照合: 初期値（分数 17/16）から上の式と定義どおりの和で進め、全部の歩の 8 マスを走行と比べる。0..5 歩は分数で厳密に、0..100 歩は 2,048 ビットで、比と全体の大きさを分けて比べる（大きさの丸め誤差は、Tri が 3 次なので毎歩 3 倍になる）。割り算は比べるときだけ。
3 512 席の 1 次の写像: 0 でない成分のある所を整数の数え上げで決める（8 席の組 1 つ、i・j・k の 1 つだけが外にある 4 席の組 6 個ずつ）。
4 種なしの状態の 2 歩の写像の固有多項式を、整数で厳密に因数分解する。
5 種ありの各歩: 1 次の写像を 0 歩から t 歩まで続けて掛け、最初の小さい変化が最大で何倍になるか（全体の大きさの方向を除いた、比の変化）。768 ビット。
6 二乗和の割合 E, B, V と内積（全部の歩）。最後の形が 1 方向だけか（i・j・k の 3 本のベクトルの積からのずれ）。
出力: runs/check_exact_rule_2x2x2_20261223/summary.txt、shares_and_growth.tsv
"""
import pathlib
from fractions import Fraction as Q
import mpmath as mp
import numpy as np
import sympy as sp
H = pathlib.Path(__file__).resolve().parent; RUN = H / "runs/sparse_n8_2x2x2_every_step_20261223"; OUT = H / "runs/check_exact_rule_2x2x2_20261223"; R2, TXT, LAST = range(2), [], 100
SEAT = [(i, j, k) for j in R2 for i in R2 for k in R2]; mp.mp.prec = 2048


def say(s):
    TXT.append(s); print(s, flush=True)


def tri(A, B, C):
    """定義どおりの和。A, B, C は {(i,j,k): 値}"""
    return {(i, j, k): sum(A[i, p, q] * B[q, j, r] * C[r, p, k] for p in R2 for q in R2 for r in R2) for i, j, k in SEAT}


def split(T, half):
    """→ e, b, x, y（それぞれ板 2 枚分）"""
    f = lambda s, a, t, c: [(T[a[0], j, a[1]] + s * T[c[0], j, c[1]]) * half for j in R2]; return f(1, (0, 0), 0, (1, 1)), f(-1, (0, 1), 0, (1, 0)), f(-1, (0, 0), 0, (1, 1)), f(1, (0, 1), 0, (1, 0))


def join(e, b, x, y):
    return {(i, j, k): {(0, 0): e[j] + x[j], (1, 1): e[j] - x[j], (0, 1): b[j] + y[j], (1, 0): y[j] - b[j]}[i, k] for i, j, k in SEAT}


dot = lambda a, b: a[0] * b[0] + a[1] * b[1]


def rule(e, b, x, y):
    E, B, V = dot(e, e), dot(b, b), dot(x, x) + dot(y, y); eb, W = dot(e, b), (x, y)
    e1 = [(E + V - B) * e[j] + 2 * sum(dot(e, v) * v[j] for v in W) - 2 * eb * b[j] for j in R2]; b1 = [(E - V - B) * b[j] + 2 * eb * e[j] + 2 * sum(dot(v, b) * v[j] for v in W) for j in R2]
    v1 = [[(E - V + B) * v[j] + 2 * dot(e, v) * e[j] + 2 * sum(dot(v, w) * w[j] for w in W) - 2 * dot(v, b) * b[j] for j in R2] for v in W]; return e1, b1, v1[0], v1[1]


def load(c, t):
    """→ (E_DEC, {席: (符号つき整数 m, 指数 h)})。値 = m × 2^(h + E_DEC)"""
    T, E = {}, None
    for l in open(RUN / c / "states" / f"state_tau_{t:06d}.tri2", encoding="ascii"):
        a = l.split()
        if a[0] == "E_DEC":
            E = int(a[1])
        if len(a) == 5 and a[0] != "#":
            s, h = a[3].lstrip("-").split("@"); h0 = s.split(".")[1]; T[int(a[0]) - 6, int(a[1]), int(a[2]) - 6] = ((-1 if a[3][0] == "-" else 1) * int(h0, 16), 4 * int(h) - 4 * len(h0) + int(a[4]))
    assert sorted(T) == sorted(SEAT) and E is not None; return E, T


def as_mp(c, t, shift=False):
    E, T = load(c, t); return {q: mp.ldexp(mp.mpf(m), h + (0 if shift else E)) for q, (m, h) in T.items()}


def proof():
    v = sp.symbols("e0 e1 b0 b1 x0 x1 y0 y1"); e, b, x, y = (list(v[2 * n:2 * n + 2]) for n in range(4)); T = join(e, b, x, y); A, B = tri(T, T, T), join(*rule(e, b, x, y)); ok = all(sp.expand(A[q] - B[q]) == 0 for q in SEAT); say(f"1 one step of Tri equals the rule, polynomial identity in 8 letters: {ok}"); assert ok
    z = {y[0]: 0, y[1]: 0}; r = rule(e, b, x, y); ok = all(sp.expand(w.subs(z)) == 0 for w in r[3]); say(f"  y = 0 stays 0: {ok}"); assert ok
    ok = all(sp.expand(w.subs({e[0]: 0, e[1]: 0})) == 0 for w in r[0]); say(f"  e = 0 stays 0: {ok}"); assert ok
    s = lambda w: [[sp.expand(u.subs({e[0]: 0, e[1]: 0, **z})) for u in p] for p in w]; _, b1, x1, _ = s(r); V, B0, V1, B1 = dot(x, x), dot(b, b), dot(x1, x1), dot(b1, b1); ok = sp.expand((V1 - B1) * (V + B0) - (V - B0) * (V1 + B1)) == 0; say(f"  e = 0 and y = 0: the shares of V and B do not change: {ok}"); assert ok
    return A, v


def against_run():
    for c in ("noseed", "seed"):
        T = {q: Q(m) * Q(2) ** (h + load(c, 0)[0]) for q, (m, h) in load(c, 0)[1].items()}; say(f"2 {c}: values at step 0: " + ", ".join(f"{q}: {v}" for q, v in T.items())); S = dict(T); worst = Q(0)
        for t in range(6):
            E, L = load(c, t); big = max(abs(v) for v in S.values()); worst = max([worst] + [abs(S[q] - Q(m) * Q(2) ** (h + E)) / big for q, (m, h) in L.items()])
            U = tri(S, S, S); assert U == join(*rule(*split(S, Q(1, 2)))); S = U
        say(f"  steps 0..5 in exact fractions (sum by the definition = rule, exactly); largest difference from the run: {'0 (exact)' if worst == 0 else '2^' + format(float(mp.log(mp.mpf(worst.numerator) / worst.denominator, 2)), '.1f')}")
        P = split({q: mp.mpf(v.numerator) / v.denominator for q, v in T.items()}, mp.mpf(1) / 2); dr, ds = [], []; nm = lambda D: mp.sqrt(sum(v * v for v in D.values())); lg = lambda v: float(mp.log(v, 2)) if v else float('-inf')
        for t in range(LAST + 1):
            A, X = join(*P), as_mp(c, t); a, z = nm(A), nm(X); ds.append(abs(z / a - 1)); dr.append(max(abs(A[q] / a - X[q] / z) for q in SEAT)); P = rule(*P)
        say(f"  steps 0..{LAST} by the rule with 2048 bits (no division in the steps), largest difference from the run: ratios of the 8 values, sign included, 2^{lg(max(dr)):.1f}; size of the whole 2^{lg(max(ds)):.1f}")
        if max(ds):
            k = [lg(ds[t + 1] / ds[t]) for t in range(50, LAST)]; say(f"    the difference of the size grows by a factor {2 ** (sum(k) / len(k)):.6f} per step over steps 50..{LAST} (3 = the rounding error of the size is cubed with the state); by step {LAST} that is 3^{LAST} = 2^{LAST * float(mp.log(3, 2)):.1f}"); assert max(ds) < mp.mpf(3) ** LAST * mp.mpf(2) ** -505
        assert max(dr) < mp.mpf(2) ** -480


def blocks():
    """0 でない成分の場所。状態は 8 席 (i,k ∈ {6,7}, j ∈ {0,1}) が全部 0 でないとして数える"""
    N = 8; I = np.zeros((N,) * 3, int); I[np.ix_([6, 7], [0, 1], [6, 7])] = 1; e = np.eye(N, dtype=int); J = np.einsum("ia,cjr,rbk->ijkabc", e, I, I) + np.einsum("jb,ipa,cpk->ijkabc", e, I, I) + np.einsum("kc,ibq,qja->ijkabc", e, I, I); J = J.reshape(512, 512)
    g = np.indices((N,) * 3); o = ((g[0] < 6).astype(int) + (g[1] > 1) + (g[2] < 6)).ravel(); n = [int((o == a).sum()) for a in range(4)]; key = np.where(g[0] < 6, 100 + g[0], np.where(g[1] > 1, 200 + g[1], np.where(g[2] < 6, 300 + g[2], 0))).ravel(); a, b = np.nonzero(J); ok = (o[a] <= 1).all() and (o[b] <= 1).all() and (key[a] == key[b]).all(); say(f"3 seats with 0, 1, 2, 3 indices outside: {n}. First-order map: nothing goes into or out of the {n[2] + n[3]} seats with 2 or 3 indices outside, and the rest splits into the 8 seats and 18 sets of 4 seats: {ok}"); assert ok


def maps(T, one, zero):
    """8 席の写像と、i・j・k の 1 つが外にある 4 席の写像（外の番号によらない）"""
    J = [[zero] * 8 for _ in range(8)]
    for n, q in enumerate(SEAT):
        D = {s: one if s == q else zero for s in SEAT}; W = [tri(D, T, T), tri(T, D, T), tri(T, T, D)]
        for m, s in enumerate(SEAT):
            J[m][n] = W[0][s] + W[1][s] + W[2][s]
    P = [(a, b) for a in R2 for b in R2]; Oi = [[sum(T[c, j, r] * T[r, b, k] for r in R2) for b, c in P] for j, k in P]; Oj = [[sum(T[i, p, a] * T[c, p, k] for p in R2) for a, c in P] for i, k in P]; Ok = [[sum(T[i, b, q] * T[q, j, a] for q in R2) for a, b in P] for i, j in P]; return J, Oi, Oj, Ok


def base():
    E, L = load("noseed", 0); T = {q: sp.Rational(m) * sp.Rational(2) ** (h + E + 1) for q, (m, h) in L.items()}; U = tri(T, T, T); x = sp.symbols("x"); W = tri(U, U, U); c = W[SEAT[0]] / T[SEAT[0]]; assert all(W[q] == c * T[q] for q in SEAT); say(f"4 no seed: Tri twice gives {c} times the state (values +1, -1), exactly"); out = []
    for nm, A, B in zip(("8 seats", "i outside, 4 seats (x6)", "j outside, 4 seats (x6)", "k outside, 4 seats (x6)"), maps(U, 1, 0), maps(T, 1, 0)):
        P = sp.Matrix(A) * sp.Matrix(B) / c; f = sp.factor(P.charpoly(x).as_expr()); say(f"  {nm}: characteristic polynomial of the 2-step map divided by {c}: {f}"); out.append(P); 
        for v in (1, 0):
            k = P.shape[0]; a, r = sp.roots(P.charpoly(x)).get(sp.Integer(v), 0), k - (P - v * sp.eye(k)).rank(); assert a == r, (nm, v, a, r)
    say("  every multiplier 1 and 0 has as many independent directions as its multiplicity (nothing grows even slowly in first order). The multiplier 9 is the size of the whole")


def seeded():
    mp.mp.prec = 768; rows = ["tau\tshare_E_unit\tshare_B_antisymmetric\tshare_V_symmetric\teb\tex\txb\tlog2_g\tlargest_growth_from_step_0_8_seats\tlargest_growth_from_step_0_504_seats\tgrowth_from_step_t_over_2_steps_8_seats\tdistance_from_one_direction"]; F = lambda v: mp.nstr(v, 12); mats = []
    for t in range(LAST + 1):
        T = as_mp("seed", t, True); n = mp.sqrt(sum(v * v for v in T.values())); T = {q: v / n for q, v in T.items()}; U = tri(T, T, T); g = mp.sqrt(sum(v * v for v in U.values())); J, *O = maps(T, mp.mpf(1), mp.mpf(0)); u = mp.matrix([U[q] / g for q in SEAT]); J = mp.matrix(J) / g; J = J - u * (u.T * J); mats.append((T, g, J, [mp.matrix(o) / g for o in O]))
    P = mp.eye(8); s0 = mp.matrix([mats[0][0][q] for q in SEAT]); P = P - s0 * s0.T; K = [mp.eye(4) for _ in range(3)]; tab = {}
    top = lambda M: mp.sqrt(max(mp.eigsy(M.T * M, eigvals_only=True)))
    for t, (T, g, J, O) in enumerate(mats):
        e, b, x, y = split(T, mp.mpf(1) / 2); assert max(abs(v) for v in y) < mp.mpf(2) ** -400; E, B, V = 2 * dot(e, e), 2 * dot(b, b), 2 * dot(x, x)
        two = top(mats[t + 1][2] * J * (mp.eye(8) - mp.matrix([T[q] for q in SEAT]) * mp.matrix([T[q] for q in SEAT]).T)) if t < LAST else mp.nan
        # 1 方向だけ（a_i m_j c_k）からのずれ：i・j・k の 3 通りの行列の、2×2 の小行列式の最大（大きさ 1 で）
        W = lambda ax: [[T[tuple({ax: r, **dict(zip([z for z in range(3) if z != ax], c))}[z] for z in range(3))] for c in ((0, 0), (0, 1), (1, 0), (1, 1))] for r in R2]; far = max(abs(w[0][c] * w[1][d] - w[0][d] * w[1][c]) for w in map(W, range(3)) for c in range(4) for d in range(c))
        r = (E, B, V, 2 * dot(e, b), 2 * dot(e, x), 2 * dot(x, b), mp.log(g, 2), top(P), max(map(top, K)), two, far); tab[t] = r; rows.append(f"{t}\t" + "\t".join(map(F, r))); P = J * P; K = [o * k for o, k in zip(O, K)]
    say("5, 6 seeded: shares of the sum of squares, largest growth of a small change put in at step 0 (ratio to the whole), distance from one direction")
    for t in [0, 1, 2, 3, 4, 5, 10, 15, 20, 30, 40, 50, 55, 60, 62, 64, 65, 66, 67, 68, 69, 70, 75, 80, 90, 100]:
        r = tab[t]; say(f"  step {t:3d}: E {mp.nstr(r[0], 6)}  B {mp.nstr(r[1], 6)}  V {mp.nstr(r[2], 6)}  |Tri|/|T|^3 {mp.nstr(2 ** r[6], 8)}  growth 0..{t}: 8 seats {mp.nstr(r[7], 6)}, 504 seats {mp.nstr(r[8], 6)}  distance {mp.nstr(r[10], 3)}")
    dn = [t for t in range(LAST) if tab[t + 1][1] >= tab[t][1]]; say(f"  steps t where the share B does not decrease from t to t+1: {dn if len(dn) < 40 else str(dn[:5]) + ' ... ' + str(dn[-3:])}"); T, g, _, _ = mats[LAST]
    e, b, x, _ = split(T, mp.mpf(1) / 2); a = [mp.sqrt(sum(T[i, j, k] ** 2 for j in R2 for k in R2)) for i in R2]; c = [mp.sqrt(sum(T[i, j, k] ** 2 for i in R2 for j in R2)) for k in R2]; cs = a[0] * c[0] + (1 if T[1, 0, 0] * T[0, 0, 1] > 0 else -1) * a[1] * c[1]
    say(f"  step {LAST}: angle between the directions along i and along k {mp.nstr(mp.degrees(mp.acos(abs(cs))), 8)} deg; cos^2 {mp.nstr(cs ** 2, 12)}; |Tri|/|T|^3 {mp.nstr(g, 12)}"); (OUT / "shares_and_growth.tsv").write_text("\n".join(rows) + "\n")


if __name__ == "__main__":
    OUT.mkdir(parents=True, exist_ok=True); proof(); against_run(); blocks(); base(); seeded(); (OUT / "summary.txt").write_text("\n".join(TXT) + "\n")
