#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""粒 2 つの位相の軸が違うとき、位相は止まるか。どの軸でも成り立つ 1 歩の厳密な式と、その式の長い繰り返し。エンジンの走行はしない。2026-12-23
粒の置き方は run_3_controls_…py の two_pairs と同じ（同じ 2 つの位置、板 0..3 と 4..7、行きの単位 1, i、帰りの単位 j, k、強さは同じ）。違うのは位相の軸だけ。
  行きの塊 L_u R(z_m)（u = 1, i）、帰りの塊 L_v R(w_m)（v = j, k）。z_m, w_m は四元数（軸は自由）。始めは z_m = 1、w_1 = 3/5 + 4/5 i、w_2 = 5/13 + 12/13 n（n は長さ 1 の軸）。
1 証明（文字式の恒等式）
   (a) 左の単位の和（check_exact_rule_of_the_pairs_…py の 1(a) と同じ）から z_m' = ∓2 Σ_n w_n z_m w_n、 w_m' = 2 Σ_n z_n w_m z_n。
   (b) 四元数の恒等式 conj(w z w) = 2 (W·z) W − |W|² z、W = conj(w)。W·z は 4 個の実数の内積。
   したがって、1 歩ごとに読み方を共役に替えると（Z = z または conj z、W = conj w または w）、1 歩は 4 次元の実ベクトルの
       Z_m' = 2 Σ_n (W_n·Z_m) W_n − (Σ|W_n|²) Z_m、  W_m' = 2 Σ_n (Z_n·W_m) Z_n − (Σ|Z_n|²) W_m   （共通の 2 倍と、板ごとの符号を除く）
   になる。1 つずつなら、互いを鏡にした鏡像である。位相 = Z と W の間の角。
   (c) 1 歩は内積の表（4×4 のグラム行列）だけで閉じる。軸の番号や四元数の表は要らない。
2 定義どおりの和による確認: 軸 i, j の始めの状態を分数で N = 12 に置き、Tri を定義どおりに 4 歩計算して、式と厳密に比べる。
3 式の長い繰り返し: 軸の角（2 つの軸の内積 n·i = 1, 4/5, 3/5, 0, −1）ごとに STEPS 歩。桁は BITS と 2 倍の 2 通りで計算し、角が一致した歩だけを使う（合わない歩は丸めで決まっているので読まない）。毎歩の割り算は無い。角を読むときだけ割る。
出力: runs/analysis_pairs_any_axes_20261223/summary.txt、angles_<軸>.tsv
"""
import importlib, pathlib, sys
from fractions import Fraction as Q
import mpmath as mp
import sympy as sp
H = pathlib.Path(__file__).resolve().parent; OUT = H / "runs/analysis_pairs_any_axes_20261223"; R6 = importlib.import_module("run_6_one_pair_with_quaternion_units_none_and_triangle_disturbance_outside_0_2p14_2p10_4096_bit_20261222"); qm = R6.qmul; TXT, RG = [], range(4); STEPS, BITS = 2000, 8192
conj = lambda a: [a[0], -a[1], -a[2], -a[3]]; add = lambda *V: [sum(c) for c in zip(*V)]; sc = lambda k, a: [k * c for c in a]; dot = lambda a, b: sum(x * y for x, y in zip(a, b)); UN = [[int(a == b) for b in RG] for a in RG]
AXES = {"same_axis": (Q(1), Q(0)), "axis_4over5": (Q(4, 5), Q(3, 5)), "axis_3over5": (Q(3, 5), Q(4, 5)), "axis_90deg": (Q(0), Q(1)), "opposite_axis": (Q(-1), Q(0))}


def say(s):
    TXT.append(s); print(s, flush=True)


def start(ax):
    return [[Q(1), Q(0), Q(0), Q(0)] for _ in range(2)], [[Q(3, 5), Q(4, 5), Q(0), Q(0)], [Q(5, 13), Q(12, 13) * ax[0], Q(12, 13) * ax[1], Q(0)]]


def quat(z, w):
    """四元数のままの 1 歩（板の符号と共通の 2 倍を除く）"""
    return [add(*(qm(qm(b, a), b) for b in w)) for a in z], [add(*(qm(qm(b, a), b) for b in z)) for a in w]


def mirror(Z, W):
    s, t = sum(dot(b, b) for b in W), sum(dot(b, b) for b in Z); return [add(*(sc(2 * dot(b, a), b) for b in W), sc(-s, a)) for a in Z], [add(*(sc(2 * dot(b, a), b) for b in Z), sc(-t, a)) for a in W]


def gram(G):
    """内積の表 G（順に Z_1, Z_2, W_1, W_2）の 1 歩。C は新しいベクトルを古いベクトルで表す係数"""
    s, t = G[2][2] + G[3][3], G[0][0] + G[1][1]; C = [[(-s if a == b else 0) if b < 2 else 2 * G[a][b] for b in RG] if a < 2 else [2 * G[a][b] if b < 2 else (-t if a == b else 0) for b in RG] for a in RG]; D = [[sum(C[a][k] * G[k][b] for k in RG) for b in RG] for a in RG]; return [[sum(D[a][k] * C[b][k] for k in RG) for b in RG] for a in RG]


def proof():
    v = sp.symbols("z0:4 w0:4"); z, w = list(v[:4]), list(v[4:]); W = conj(w); A, B = conj(qm(qm(w, z), w)), add(sc(2 * dot(W, z), W), sc(-dot(W, W), z)); ok = all(sp.expand(a - b) == 0 for a, b in zip(A, B)); say(f"1 (b) conj(w z w) = 2 (W.z) W - |W|^2 z with W = conj(w), polynomial identity in 8 letters: {ok}"); assert ok
    u = sp.symbols("u0:16"); V = [list(u[4 * a:4 * a + 4]) for a in RG]; G = [[dot(a, b) for b in V] for a in V]; Z1, W1 = mirror(V[:2], V[2:]); N = Z1 + W1; g = gram([[sp.Symbol(f"g{min(a, b)}{max(a, b)}") for b in RG] for a in RG]); sub = {sp.Symbol(f"g{a}{b}"): G[a][b] for a in RG for b in range(a, 4)}
    pt = [dict(zip(u, [((7 * k * k + 3 * k + s * (5 * k + 2)) % 19) - 9 for k in range(16)])) for s in range(6)]; ok = all(int(g[a][b].subs({k: x.subs(p) for k, x in sub.items()})) == int(dot(N[a], N[b]).subs(p)) for p in pt for a in RG for b in RG); say(f"  (c) the table of the inner products follows by bilinearity; program checked in integers at {len(pt)} points: {ok}"); assert ok


def definition():
    N = 12; z, w = start(AXES["axis_90deg"]); T = {}
    def put(z, w, sg, t):
        X = {}
        for m in range(2):
            for p in RG:
                o = (0, 4) if (p < 2) == (t % 2 == 0) else (4, 0)
                for c in RG:
                    col = qm(UN[p], qm(UN[c], z[m] if p < 2 else w[m]))
                    for r in RG:
                        if col[r]:
                            X[o[0] + r, 4 * m + p, o[1] + c] = sg[p] * col[r]
        return X
    T = put(z, w, [1] * 4, 0); sg, two = [1] * 4, 1
    for t in range(1, 5):
        by = {}
        for (i, j, k), v in T.items():
            by.setdefault(j, {}).setdefault(i, []).append((k, v))
        S = {}
        for j in by:                                   # Σ_pqr T_ipq T_qjr T_rpk、0 でない項だけ
            for p in by:
                for i, qs in by[p].items():
                    for q, a in qs:
                        for r, b in by[j].get(q, []):
                            for k, c in by[p].get(r, []):
                                S[i, j, k] = S.get((i, j, k), 0) + a * b * c
        T = {q: v for q, v in S.items() if v}; z, w = quat(z, w); z, w = [sc(2, a) for a in z], [sc(2, a) for a in w]; sg = [-sg[0], sg[1], sg[2], sg[3]]; ok = put(z, w, sg, t) == T; say(f"2 axes i and j, step {t}: sum by the definition on 12x12x12 = the rule, exactly in fractions: {ok}"); assert ok


def iterate(name, ax, bits, steps):
    mp.mp.prec = bits; f = lambda q: mp.mpf(q.numerator) / q.denominator; z, w = start(ax); V = [[f(c) for c in a] for a in z] + [[f(c) for c in conj(a)] for a in w]; G = [[dot(a, b) for b in V] for a in V]; R = []
    for t in range(steps + 1):
        n = [mp.sqrt(G[a][a]) for a in RG]; R.append([G[a][b] / n[a] / n[b] for a, b in ((0, 2), (0, 3), (1, 2), (1, 3), (0, 1), (2, 3))] + [G[1][1] / G[0][0], G[3][3] / G[2][2]]); G = gram(G)
    return R


def main():
    OUT.mkdir(parents=True, exist_ok=True); proof(); definition(); deg = lambda c: float(mp.degrees(mp.acos(max(-1, min(1, c)))))
    for name, ax in AXES.items():
        A, B = iterate(name, ax, BITS, STEPS), iterate(name, ax, 2 * BITS, STEPS); d = [max(abs(x - y) for x, y in zip(a, b)) for a, b in zip(A, B)]; good = next((t for t, e in enumerate(d) if e > mp.mpf(2) ** -60), STEPS + 1); say(f"3 {name}: {BITS} and {2 * BITS} bits agree to 2^-60 for steps 0..{good - 1}")
        rows = ["tau\tangle_Z1_W1\tangle_Z1_W2\tangle_Z2_W1\tangle_Z2_W2\tangle_Z1_Z2\tangle_W1_W2\tratio_of_squares_Z2_Z1\tratio_of_squares_W2_W1"]; V = [[deg(c) for c in r[:6]] + [float(r[6]), float(r[7])] for r in B[:good]]; rows += [f"{t}\t" + "\t".join(f"{x:.12g}" for x in r) for t, r in enumerate(V)]; (OUT / f"angles_{name}.tsv").write_text("\n".join(rows) + "\n")
        for t in [*range(0, 9), 15, 16, 17, 18, 30, 31, 32, 33, 60, 61, 100, 101, 500, 501, 1000, 1001, 1997, 1998, 1999, 2000]:
            if t < good:
                say(f"  step {t:4d}: Z1-W1 {V[t][0]:9.4f}  Z1-W2 {V[t][1]:9.4f}   Z1-Z2 {V[t][4]:8.4f}  W1-W2 {V[t][5]:8.4f}   ratios {V[t][6]:.6f} {V[t][7]:.6f}")
    (OUT / "summary.txt").write_text("\n".join(TXT) + "\n")


if __name__ == "__main__":
    main()
