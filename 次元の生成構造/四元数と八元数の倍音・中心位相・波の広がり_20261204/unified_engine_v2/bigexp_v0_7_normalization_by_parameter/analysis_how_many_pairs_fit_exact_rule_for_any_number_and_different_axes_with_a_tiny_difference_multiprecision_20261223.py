#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""粒は何粒まで入るか。また、軸が違う粒 2 つは何が原因で止まるか（丸めほどの小さい差を入れた式の繰り返し）。エンジンの走行はしない。2026-12-23
式は analysis_pairs_with_any_axes_…py で証明したもの（粒の数によらない）。
1 数の上限（同じ 2 つの位置、板だけ別。1 粒に板 4 枚、位置 8 番号）
   (a) 同じ軸なら z_m' = z_m Σ_n w_n²、w_m' = w_m Σ_n z_n²（共通の 2 倍と符号を除く）。全部の粒に同じ複素数が掛かるので、何粒でも、強さの比と位相の差は変わらない。
       定義どおりの和で、N = 12 に粒 3 つ（板 12 枚を使い切る）を置いて 4 歩、分数で厳密に確かめる。
   (b) 読み分けられる数: 板の組を回す読み替え（粒の番号 m の直交変換。行きと帰りで別々）で、行きは z_1..z_M の張る次元まで、帰りも同じ数まで減らせる。同じ軸なら 2、軸が自由でも 4 が上限。グラム行列の階数で数える。
   (c) 位置を共有しない粒: M_p が位置の組ごとの塊に分かれるので、互いに影響しない。板は共有できる。大きさは組ごとに 3 乗で進むので、大きさの比のずれは対数で 1 歩に 3 倍になる。
       定義どおりの和で、N = 16 に位置の別な粒 2 つを同じ板に置き、別々に計算したものの和と厳密に一致することを確かめる。
   (d) 外の小さい値の倍率 Σ|w|²/|Σw²|。1 になるのは全部の位相が（180° を除いて）そろうときだけ。Σw² = 0 の置き方では、行きの塊が次の歩で全部 0 になる。
2 軸が違う粒 2 つ: 2 つ目の行きの塊の 1 成分に 2^-E の差を入れ、式で繰り返す（E = なし、52、200）。2 通りの桁で一致した歩だけ読む。
   休み = Z と W の角 4 つが、2 歩前から 1e-6 度以上動かない状態が STOP 歩以上続く区間。区間の始めと、再び動き出した歩を書く。
出力: runs/analysis_how_many_pairs_20261223/summary.txt、angles_<軸>_<差>.tsv
"""
import importlib, pathlib
from fractions import Fraction as Q
import mpmath as mp
import sympy as sp
P = importlib.import_module("analysis_pairs_with_any_axes_exact_rule_as_mirror_images_of_4_vectors_proof_and_long_iteration_multiprecision_20261223"); qm, dot, conj, sc, quat, mirror, start, AXES, UN, RG = P.qm, P.dot, P.conj, P.sc, P.quat, P.mirror, P.start, P.AXES, P.UN, P.RG
OUT = P.H / "runs/analysis_how_many_pairs_20261223"; TXT = []; STEPS, BITS, STOP = 1000, 4096, 50; UNIT = [(Q(3, 5), Q(4, 5)), (Q(5, 13), Q(12, 13)), (Q(8, 17), Q(15, 17)), (Q(7, 25), Q(24, 25)), (Q(20, 29), Q(21, 29))]


def say(s):
    TXT.append(s); print(s, flush=True)


def put(z, w, sg, t, pos=0, plate=0):
    X = {}
    for m in range(len(z)):
        for p in RG:
            o = (0, 4) if (p < 2) == (t % 2 == 0) else (4, 0)
            for c in RG:
                for r, v in enumerate(qm(UN[p], qm(UN[c], z[m] if p < 2 else w[m]))):
                    if v:
                        X[pos + o[0] + r, plate + 4 * m + p, pos + o[1] + c] = sg[p] * v
    return X


def tri(T):
    by, S = {}, {}
    for (i, j, k), v in T.items():
        by.setdefault(j, {}).setdefault(i, []).append((k, v))
    for j in by:
        for p in by:
            for i, qs in by[p].items():
                for q, a in qs:
                    for r, b in by[j].get(q, []):
                        for k, c in by[p].get(r, []):
                            S[i, j, k] = S.get((i, j, k), 0) + a * b * c
    return {q: v for q, v in S.items() if v}


def number():
    one = [Q(1), Q(0), Q(0), Q(0)]; qi = lambda c: [c[0], c[1], Q(0), Q(0)]
    for M in (1, 2, 3):
        z, w, sg = [one] * M, [qi(c) for c in UNIT[:M]], [1] * 4; T = put(z, w, sg, 0); w0 = w; ok = True
        for t in range(1, 5):
            T = tri(T); z, w = quat(z, w); z, w = [sc(2, a) for a in z], [sc(2, a) for a in w]; sg = [-sg[0], sg[1], sg[2], sg[3]]; ok &= put(z, w, sg, t) == T; ok &= all(qm(w[m], w0[0]) == qm(w[0], w0[m]) and z[m] == z[0] for m in range(M))
        say(f"1 (a) {M} pair(s) on {4 * M} plates of N = 12, same axis, 4 steps: sum by the definition = rule, and ratios and differences of phases unchanged, exactly: {ok}"); assert ok
    for nm, V in (("same axis, 5 pairs", [qi(c) for c in UNIT]), ("axes i, j, k, (3i+4j)/5, (3j+4k)/5, 5 pairs", [[c[0], c[1] * a, c[1] * b, c[1] * d] for c, (a, b, d) in zip(UNIT, ((1, 0, 0), (0, 1, 0), (0, 0, 1), (Q(3, 5), Q(4, 5), 0), (0, Q(3, 5), Q(4, 5))))])):
        say(f"  (b) {nm}: rank of the table of inner products of the returning blocks {sp.Matrix(5, 5, lambda a, b: sp.Rational(*dot(V[a], V[b]).as_integer_ratio())).rank()}")
    A, B = put([one], [qi(UNIT[0])], [1] * 4, 0), put([sc(Q(17, 16), one)], [sc(Q(17, 16), qi(UNIT[1]))], [1] * 4, 0, pos=8); X, Y, Z = A, B, {**A, **B}; ok = True
    for t in range(4):
        X, Y, Z = tri(X), tri(Y), tri(Z); ok &= Z == {**X, **Y}
    say(f"  (c) two pairs at positions 0..7 and 8..15 on the same 4 plates, 4 steps: together = each alone, exactly: {ok}"); assert ok
    n2 = lambda T: sum(v * v for v in T.values()); mp.mp.prec = 200; r = mp.log(mp.mpf(1) * (n2(Y) / n2(X)).numerator / (n2(Y) / n2(X)).denominator) / mp.log(mp.mpf(17) / 16) / 2; say(f"      ratio of the sizes 17/16 at step 0 is (17/16)^{mp.nstr(r, 12)} at step 4 (3^4 = 81)"); assert abs(r - 81) < 1e-30
    for M in range(1, 6):
        w = UNIT[:M]; s = [sum(a * a - b * b for a, b in w), sum(2 * a * b for a, b in w)]; f = mp.sqrt(mp.mpf(1) * M * M / float(1)) / mp.sqrt(mp.mpf((s[0] ** 2 + s[1] ** 2).numerator) / (s[0] ** 2 + s[1] ** 2).denominator); say(f"  (d) {M} pair(s), phases " + ", ".join(mp.nstr(mp.degrees(mp.atan2(mp.mpf(b.numerator) / b.denominator, mp.mpf(a.numerator) / a.denominator)), 6) for a, b in w) + f" deg: small values outside grow by {mp.nstr(f, 8)} per step against the pairs")
    z, w = quat([one, one], [one, [Q(0), Q(1), Q(0), Q(0)]]); say(f"      two pairs 90 deg apart: forward blocks after one step {[[str(c) for c in a] for a in z]} (exactly 0)")


def iterate(ax, E, bits):
    mp.mp.prec = bits; f = lambda q: mp.mpf(q.numerator) / q.denominator; z, w = start(ax); Z, W = [[f(c) for c in a] for a in z], [[f(c) for c in conj(a)] for a in w]; R = []
    if E is not None:
        Z[1][3] += mp.ldexp(mp.mpf(1), -E)
    for t in range(STEPS + 1):
        n = lambda a: mp.sqrt(dot(a, a)); R.append([dot(Z[a], W[b]) / n(Z[a]) / n(W[b]) for a in (0, 1) for b in (0, 1)] + [dot(Z[0], Z[1]) / n(Z[0]) / n(Z[1]), dot(W[0], W[1]) / n(W[0]) / n(W[1])] + [dot(Z[1], Z[1]) / dot(Z[0], Z[0]), dot(W[1], W[1]) / dot(W[0], W[0])]); Z, W = mirror(Z, W)
    return R


def axes():
    deg = lambda c: float(mp.degrees(mp.acos(max(-1, min(1, c)))))
    for name, ax in AXES.items():
        for E in (None, 52, 200):
            A, B = iterate(ax, E, BITS), iterate(ax, E, 2 * BITS); good = next((t for t, (a, b) in enumerate(zip(A, B)) if max(abs(x - y) for x, y in zip(a, b)) > mp.mpf(2) ** -60), STEPS + 1); V = [[deg(c) for c in r[:6]] + [float(r[6]), float(r[7])] for r in B[:good]]; tag = "none" if E is None else f"2p{E}"
            (OUT / f"angles_{name}_{tag}.tsv").write_text("tau\tZ1_W1\tZ1_W2\tZ2_W1\tZ2_W2\tZ1_Z2\tW1_W2\tratio_of_squares_Z\tratio_of_squares_W\n" + "\n".join(f"{t}\t" + "\t".join(f"{x:.12g}" for x in r) for t, r in enumerate(V)) + "\n")
            still = [t >= 2 and max(abs(V[t][c] - V[t - 2][c]) for c in range(4)) < 1e-6 for t in range(good)] + [False]; rest, t0 = [], None
            for t, q in enumerate(still):
                if q and t0 is None:
                    t0 = t
                if not q and t0 is not None:
                    rest += [(t0, t - 1, f"{V[t0][0]:.2f} {V[t0][1]:.2f}")] if t - t0 >= STOP else []; t0 = None
            stop = "none" if not rest else ", ".join(f"steps {x}..{y}{' (to the end)' if y == good - 1 else ''} at Z1-W1, Z1-W2 = {v}" for x, y, v in rest); a = [r[0] for r in V[-100:]]; off = next((t for t, r in enumerate(V) if r[4] > 1), None)
            say(f"2 {name}, difference {tag}: agree to step {good - 1}; Z1 and Z2 more than 1 deg apart from step {off}; rests of {STOP} steps or more: {stop}; last step: Z1-W1 {V[-1][0]:.4f} Z1-W2 {V[-1][1]:.4f} Z2-W1 {V[-1][2]:.4f} Z2-W2 {V[-1][3]:.4f} Z1-Z2 {V[-1][4]:.4f} W1-W2 {V[-1][5]:.4f}, ratios {V[-1][6]:.4f} {V[-1][7]:.4f}; last 100 steps Z1-W1 {min(a):.3f}..{max(a):.3f}")


if __name__ == "__main__":
    OUT.mkdir(parents=True, exist_ok=True); number(); axes(); (OUT / "summary.txt").write_text("\n".join(TXT) + "\n")
