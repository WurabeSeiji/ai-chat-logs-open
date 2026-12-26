#!/usr/bin/env python3
"""N = 8。板の位相を 2 次式で置いたとき、S = Σ_p x_p² がどうなるかを c・b の 1,024 通り全部について表にする。2026-12-26
Tri は計算しない。歩も進めない。使うのは整数だけ。

置き方:  8×8 の行列 C を「1 つずらす置換で、一周したところだけ i を掛ける」ものにする（C e_k = e_{k+1}、C e_7 = i e_0）。C^8 = i。
         板 p（p = 0..7）を M_p = C^(m_p)、m_p = (c p² + b p) mod 32 と置く。板の位相は m_p / 32 回転。
         T[i][p][k] = (M_p) の (i, k) 成分。
S:       交換する板では Tri の 1 歩は M_j′ = S M_j、S = Σ_p M_p²（板の式 M_j′ = Σ_p M_p M_j M_p から）。
         S = Σ_p C^(2 m_p)。C を ζ（1 の原始 32 乗根）と見て、ζ^0..ζ^15 の整数係数 16 個で持つ（ζ^16 = −1）。
判定:    1 位相が全部違う      : 8 個の m_p が全部違う
         2 S が残る形          : S = i^a (1+i)^n C^s（s = 0, 2, 4, 6）と書ける。これは「2 の累乗（半整数乗を含む）× 1 の冪根」と同じで、
                                 マスが 0・±1・±i・±1±i の形のまま掛け算できる。S = 0 は別扱い（1 歩で全部 0）。
         3 模様が動く          : 2 を満たし、s ≠ 0（S にずらしが入っている）
確かめ:  a. 行列 C を整数（ガウス整数）で作り、C^8 = i I を確かめる
         b. 全 1,024 行で、S を行列の足し算 Σ_p C^(2 m_p) でも作り、係数から作った行列 Σ_k (係数_k) C^k と同じことを確かめる
         c. 「S が残る形」を 2 通りで判定して一致を確かめる: (i) i^a (1+i)^n C^s の一覧との照合、(ii) S × (S の共役) が 2 の累乗だけになること
         d. 手計算した 2 例: (c, b) = (1, 0) で S = 2(1+i)、(1, 1) で S = 0
出力:    results/table_of_s_for_all_c_b.tsv（1,024 行）、results/summary.txt
使い方:  python3 このファイル make"""
import itertools, sys, time
from pathlib import Path
HERE = Path(__file__).resolve().parent; OUT = HERE / "results"; N = 8; Q = 32

# ---- ζ（1 の原始 32 乗根）の整数係数 16 個 ----
def zpow(e):
    e %= 32; v = [0] * 16; v[e % 16] = -1 if e >= 16 else 1; return v
def zadd(u, v): return [a + b for a, b in zip(u, v)]
def zmul(u, v):
    w = [0] * 16
    for i, a in enumerate(u):
        if a:
            for j, b in enumerate(v):
                if b:
                    k = i + j
                    if k >= 16: w[k - 16] -= a * b
                    else: w[k] += a * b
    return w
def zconj(u):
    w = [0] * 16
    for k, a in enumerate(u):
        if a: w = zadd(w, [a * t for t in zpow(-k)])
    return w
ONE = zpow(0); I_ = zpow(8); ONE_PLUS_I = zadd(ONE, I_)
def normal_forms(nmax):
    """i^a (1+i)^n C^s（a = 0..3、n = 0..nmax、s = 0, 2, 4, 6）の係数 → (a, n, s)。C^8 = i なので s は 8 未満に限れば重複しない（重複したら止まる）。"""
    D = {}
    for n in range(nmax + 1):
        g = ONE
        for _ in range(n): g = zmul(g, ONE_PLUS_I)
        for a in range(4):
            h = g
            for _ in range(a): h = zmul(h, I_)
            for s in (0, 2, 4, 6):
                key = tuple(zmul(h, zpow(s))); assert key not in D, "normal form not unique"; D[key] = (a, n, s)
    return D

# ---- 行列（ガウス整数、成分は (実部, 虚部)）----
def mmul(A, B):
    R = [[(0, 0)] * N for _ in range(N)]
    for i in range(N):
        for k in range(N):
            a = A[i][k]
            if a == (0, 0): continue
            for j in range(N):
                b = B[k][j]
                if b == (0, 0): continue
                r = R[i][j]; R[i][j] = (r[0] + a[0] * b[0] - a[1] * b[1], r[1] + a[0] * b[1] + a[1] * b[0])
    return R
def madd(A, B): return [[(A[i][j][0] + B[i][j][0], A[i][j][1] + B[i][j][1]) for j in range(N)] for i in range(N)]
def mscale(A, t): return [[(A[i][j][0] * t, A[i][j][1] * t) for j in range(N)] for i in range(N)]
def matrix_C():
    C = [[(0, 0)] * N for _ in range(N)]
    for k in range(N - 1): C[k + 1][k] = (1, 0)
    C[0][N - 1] = (0, 1); return C
def powers_of_C():
    C = matrix_C(); P = [[[(1, 0) if i == j else (0, 0) for j in range(N)] for i in range(N)]]
    for _ in range(31): P.append(mmul(P[-1], C))
    return P

def main():
    if len(sys.argv) < 2 or sys.argv[1] != "make": print(__doc__); return
    OUT.mkdir(exist_ok=True); log = [f"made {time.strftime('%Y-%m-%d %H:%M:%S')}; no Tri is computed"]
    P = powers_of_C(); iI = [[(0, 1) if i == j else (0, 0) for j in range(N)] for i in range(N)]
    assert P[8] == iI and mmul(P[31], P[1]) == P[0], "C^8 = i I or C^32 = I fails"           # 確かめ a
    assert all(sum(1 for i in range(N) for j in range(N) if P[e][i][j] != (0, 0)) == N for e in range(32))
    assert all(P[e][i][j] in ((0, 0), (1, 0), (-1, 0), (0, 1), (0, -1)) for e in range(32) for i in range(N) for j in range(N))
    log.append("check a: C^8 = i I and C^32 = I; every power of C has 8 non-zero entries, each 1, -1, i or -i: passed")
    NF = normal_forms(8); rows = []; n_b = n_c = 0
    for c, b in itertools.product(range(Q), repeat=2):
        m = [(c * p * p + b * p) % Q for p in range(N)]; S = [0] * 16
        for mp in m: S = zadd(S, zpow(2 * mp))
        assert all(S[k] == 0 for k in range(1, 16, 2))
        SM = [[(0, 0)] * N for _ in range(N)]                                                   # 確かめ b
        for mp in m: SM = madd(SM, P[(2 * mp) % 32])
        SK = [[(0, 0)] * N for _ in range(N)]
        for k, a in enumerate(S):
            if a: SK = madd(SK, mscale(P[k], a))
        assert SM == SK, f"matrix sum and coefficients differ at c = {c}, b = {b}"; n_b += 1
        nf = NF.get(tuple(S)); SS = zmul(S, zconj(S)); pure = all(SS[k] == 0 for k in range(1, 16)) and SS[0] > 0 and SS[0] & (SS[0] - 1) == 0
        assert (nf is not None) == pure, f"the two tests of the form of S disagree at c = {c}, b = {b}"; n_c += 1   # 確かめ c
        zero = not any(S); kind = "zero" if zero else ("kept_form" if nf else "other")
        distinct = len(set(m)); nd = [(m[p + 1] - m[p]) % Q for p in range(N - 1)]
        pair = [min((m[p] - m[q]) % Q, (m[q] - m[p]) % Q) for p in range(N) for q in range(p)]
        c1 = distinct == N; c2 = kind == "kept_form"; c3 = c2 and nf[2] != 0
        rows.append(dict(c=c, b=b, m=" ".join(map(str, m)), distinct_phases=distinct, neighbour_differences=" ".join(map(str, nd)), distinct_neighbour_differences=len(set(nd)),
                         distinct_pair_differences_of_28=len(set(pair)), S_coefficients_zeta16_0_to_7=" ".join(str(S[2 * k]) for k in range(8)), S_times_conjugate_constant=SS[0],
                         kind_of_S=kind, a=nf[0] if nf else "", n=nf[1] if nf else "", s=nf[2] if nf else "", cond1_all_phases_distinct=int(c1), cond2_S_kept_form=int(c2), cond3_pattern_moves=int(c3), all_three=int(c1 and c2 and c3)))
    log.append(f"check b: S as a sum of matrices = S from the coefficients, {n_b} rows: passed"); log.append(f"check c: the two tests of the form of S agree, {n_c} rows: passed")
    r10 = next(r for r in rows if r["c"] == 1 and r["b"] == 0); r11 = next(r for r in rows if r["c"] == 1 and r["b"] == 1)
    two_1_plus_i = tuple(zmul([2 * t for t in ONE], ONE_PLUS_I))
    assert NF[two_1_plus_i] == (r10["a"], r10["n"], r10["s"]) and r11["kind_of_S"] == "zero"                    # 確かめ d
    log.append(f"check d: (c, b) = (1, 0) gives S = 2(1+i) = i^{r10['a']} (1+i)^{r10['n']} C^{r10['s']}; (1, 1) gives S = 0: passed")
    cols = list(rows[0])
    with open(OUT / "table_of_s_for_all_c_b.tsv", "w") as f:
        f.write("\t".join(cols) + "\n")
        for r in rows: f.write("\t".join(str(r[k]) for k in cols) + "\n")
    cnt = lambda pred: sum(1 for r in rows if pred(r))
    log += ["", f"rows: {len(rows)}", f"kind of S: zero {cnt(lambda r: r['kind_of_S'] == 'zero')}, kept form {cnt(lambda r: r['kind_of_S'] == 'kept_form')}, other {cnt(lambda r: r['kind_of_S'] == 'other')}",
            f"condition 1 (all 8 phases distinct): {cnt(lambda r: r['cond1_all_phases_distinct'])}", f"condition 2 (S of the kept form): {cnt(lambda r: r['cond2_S_kept_form'])}",
            f"condition 3 (2 and s != 0): {cnt(lambda r: r['cond3_pattern_moves'])}", f"conditions 1 and 2: {cnt(lambda r: r['cond1_all_phases_distinct'] and r['cond2_S_kept_form'])}",
            f"all three: {cnt(lambda r: r['all_three'])}", "", "kind of S by number of distinct phases (distinct: zero / kept form / other):"]
    for d in sorted({r["distinct_phases"] for r in rows}):
        log.append(f"   {d}: {cnt(lambda r: r['distinct_phases'] == d and r['kind_of_S'] == 'zero')} / {cnt(lambda r: r['distinct_phases'] == d and r['kind_of_S'] == 'kept_form')} / {cnt(lambda r: r['distinct_phases'] == d and r['kind_of_S'] == 'other')}")
    log += ["", "kept form: (a, n, s) of S = i^a (1+i)^n C^s and number of rows; then how many of them have all 8 phases distinct:"]
    for key in sorted({(r["a"], r["n"], r["s"]) for r in rows if r["kind_of_S"] == "kept_form"}, key=lambda k: (k[1], k[2], k[0])):
        sel = [r for r in rows if (r["a"], r["n"], r["s"]) == key]; log.append(f"   a = {key[0]}, n = {key[1]}, s = {key[2]}: {len(sel)} rows, {sum(r['cond1_all_phases_distinct'] for r in sel)} with all phases distinct")
    log += ["", "rows with conditions 1 and 2 (c, b; m; neighbour differences; distinct pair differences of 28; a, n, s):"]
    for r in rows:
        if r["cond1_all_phases_distinct"] and r["cond2_S_kept_form"]: log.append(f"   c = {r['c']:>2d}, b = {r['b']:>2d}; m = {r['m']}; {r['neighbour_differences']}; {r['distinct_pair_differences_of_28']}; a = {r['a']}, n = {r['n']}, s = {r['s']}")
    log += ["", "kind 'other': values of S x conjugate(S) constant term met (value: rows):"]
    oc = {}
    for r in rows:
        if r["kind_of_S"] == "other": oc[r["S_times_conjugate_constant"]] = oc.get(r["S_times_conjugate_constant"], 0) + 1
    log.append("   " + ", ".join(f"{k}: {v}" for k, v in sorted(oc.items())))
    (OUT / "summary.txt").write_text("\n".join(log) + "\n"); print("\n".join(log))
if __name__ == "__main__": main()
