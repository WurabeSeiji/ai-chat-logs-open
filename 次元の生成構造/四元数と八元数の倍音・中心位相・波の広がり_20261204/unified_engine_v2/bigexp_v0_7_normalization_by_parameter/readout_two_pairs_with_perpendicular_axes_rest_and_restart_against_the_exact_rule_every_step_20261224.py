#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""軸が直角の粒 2 つの走行（全部の歩）の読出し。位相は 90° で休むか、また動き出すか。式と合うか。2026-12-24
1 照合（全部の歩、全部の席）
   (a) 1 歩ずつ: 保存した t 歩目の塊から四元数 z_m, w_m を読み、1 歩の厳密な式で t+1 歩目を作り、保存した t+1 歩目と比べる。
   (b) 始めから: 同じ初期値を式だけで繰り返し（走行の桁 + 1,024 ビット）、各歩の状態と比べる。比（全体の大きさで割った値）と、大きさを分ける。
   (c) 粒の外の席に値があるか。板 2 枚（行きの 1 と i、帰りの j と k）の塊が同じ四元数で書けるか。
   (a) の差は、丸めが作る「四元数で書けない成分」と同じ大きさであることを歩ごとに確かめる（始めは差が 2^(32-桁) 未満という条件にしていたが、この成分が 400 歩ごろまで育つため止まった。原因の確認は check_where_the_one_step_…py）。
2 角: 走行の状態だけから読む。z_m と conj(w_n) の間の角 4 つ、z どうし、w どうし、強さの比、および 4 つの角の cos の log2（90° までの近さ）。
   休みの判定は analysis_how_many_pairs_…py と同じ（4 つの角が 2 歩前から 1e-6 度以上動かない状態が 50 歩以上）。
   同じ初期値の、式だけの表（同プログラムの angles_axis_90deg_2p52.tsv）とも比べる。
割り算は、角と比を読むときだけ使う。
出力: runs/two_pairs_perpendicular_axes_every_step_20261224/readout_summary.txt、readout_angles.tsv
"""
import importlib
import mpmath as mp
C = importlib.import_module("check_exact_rule_of_the_pairs_and_growth_of_small_values_outside_proof_and_every_saved_step_multiprecision_20261223"); R = importlib.import_module("run_1_two_pairs_with_perpendicular_axes_difference_2p52_none_every_step_0_to_1000_12288_bit_20261224"); P = importlib.import_module("analysis_pairs_with_any_axes_exact_rule_as_mirror_images_of_4_vectors_proof_and_long_iteration_multiprecision_20261223")
OUT, D = R.OUT, R.OUT / f"none__{R.CASE}"; RG, quat, dot, conj, sc, qm = range(4), P.quat, P.dot, P.conj, P.sc, P.qm; TXT, STOP = [], 50
PROD = {(p, c, n): qm(P.UN[p], qm(P.UN[c], P.UN[n])) for p in RG for c in RG for n in RG}   # e_p e_c e_n の係数（0, ±1）


def say(s):
    TXT.append(s); print(s, flush=True)


def put(z, w, s0, t):
    """式の四元数 → 全部の席の値。s0 は単位 1 の板の符号"""
    X = {}
    for m in range(2):
        for p in RG:
            a, b = (0, 4) if (p < 2) == (t % 2 == 0) else (4, 0); q = z[m] if p < 2 else w[m]
            for c in RG:
                for r in RG:
                    X[a + r, 4 * m + p, b + c] = (s0 if p == 0 else 1) * sum(PROD[p, c, n][r] * q[n] for n in RG if PROD[p, c, n][r])
    return X


def take(Y, s0, t):
    """保存した状態 → 四元数。板ごとに 16 席への射影（4 で割るのは塊の中の同じ値 4 個の平均）"""
    V = []
    for m in range(2):
        for p in RG:
            a, b = (0, 4) if (p < 2) == (t % 2 == 0) else (4, 0); V.append([(s0 if p == 0 else 1) * sum(PROD[p, c, n][r] * Y.get((a + r, 4 * m + p, b + c), 0) for c in RG for r in RG if PROD[p, c, n][r]) / 4 for n in RG])
    return V


def main():
    S = C.verified(D); prec = C.lines_prec(S[0]); assert sorted(S) == list(range(R.STEPS + 1)); mp.mp.prec = prec + 1024; f = lambda q: mp.mpf(q.numerator) / q.denominator; lg = lambda v: "0 (exact)" if v == 0 else f"2^{float(mp.log(v, 2)):.0f}"; n = lambda a: mp.sqrt(dot(a, a)); big = lambda D: mp.sqrt(sum(v * v for v in D.values())); deg = lambda c: float(mp.degrees(mp.acos(max(-1, min(1, c)))))
    z, w, s0 = [[f(c) for c in a] for a in R.Z], [[f(c) for c in a] for a in R.W], 1; one = ratio = size = plates = mp.mpf(0); OFF, ONE = [], []; nxt, V, LC, outside = None, [], [], 0
    for t in range(R.STEPS + 1):
        E, T = C.lines(S[t]); Y = {q: mp.ldexp(mp.mpf(v), h + E) for q, (v, h) in T.items()}; X = put(z, w, s0, t); outside += sum(q not in X for q in Y); a, b = big(X), big(Y); size = max(size, abs(b / a - 1)); ratio = max(ratio, max(abs(X[q] / a - Y.get(q, 0) / b) for q in X))
        if nxt is not None:
            ONE.append(max(abs(nxt[q] - Y.get(q, 0)) for q in nxt) / b); one = max(one, ONE[-1])
        U = take(Y, s0, t); plates = max([plates] + [abs(x - y) / b for i, j in ((0, 1), (2, 3), (4, 5), (6, 7)) for x, y in zip(U[i], U[j])]); zz, ww = [U[0], U[4]], [U[2], U[6]]; A = [dot(zz[i], conj(ww[j])) / n(zz[i]) / n(ww[j]) for i in (0, 1) for j in (0, 1)]
        V.append([deg(c) for c in A] + [deg(dot(zz[0], zz[1]) / n(zz[0]) / n(zz[1])), deg(dot(ww[0], ww[1]) / n(ww[0]) / n(ww[1])), float(dot(zz[1], zz[1]) / dot(zz[0], zz[0])), float(dot(ww[1], ww[1]) / dot(ww[0], ww[0]))]); LC.append([float(mp.log(abs(c), 2)) if c else float("-inf") for c in A])
        F = put(zz, ww, s0, t); OFF.append(max(abs(F[q] - Y.get(q, 0)) for q in F) / b); z2, w2 = quat(zz, ww); nxt = put([sc(2, q) for q in z2], [sc(2, q) for q in w2], -s0, t + 1); z, w = quat(z, w); z, w = [sc(2, q) for q in z], [sc(2, q) for q in w]; s0 = -s0
    say(f"1 {len(S)} saved steps 0..{R.STEPS}, {prec} bits, sha256 of every state file agrees. Values outside the two pairs, all steps together: {outside}. The two plates of each block give the same quaternion up to {lg(plates)}")
    say(f"  (a) step t -> t+1 by the rule against the saved step t+1, all seats, largest difference against the whole size: {lg(one)}"); say(f"  (b) rule from step 0 alone against every saved step: ratios {lg(ratio)}, size {lg(size)}"); k = [ONE[t] / (OFF[t] + OFF[t + 1] + mp.ldexp(mp.mpf(1), -prec)) for t in range(R.STEPS)]
    say(f"      part of the blocks that is not of the form unit x quaternion (0 in the rule, made by rounding), against the whole: " + ", ".join(f"step {t} {lg(OFF[t])}" for t in (1, 100, 200, 300, 400, 500, 750, 1000)) + f". The difference (a) divided by this part is at most {float(max(k)):.3g} in every step"); assert outside == 0 and max(k) < 8 and max(OFF) < mp.mpf(2) ** -4096 and max(ratio, size) < mp.mpf(2) ** -4096
    (OUT / "readout_angles.tsv").write_text("tau\tZ1_W1\tZ1_W2\tZ2_W1\tZ2_W2\tZ1_Z2\tW1_W2\tratio_of_squares_Z\tratio_of_squares_W\tlog2_cos_Z1_W1\tlog2_cos_Z1_W2\tlog2_cos_Z2_W1\tlog2_cos_Z2_W2\n" + "\n".join(f"{t}\t" + "\t".join(f"{x:.12g}" for x in r + l) for t, (r, l) in enumerate(zip(V, LC))) + "\n")
    past = [list(map(float, l.split("\t")[1:])) for l in (C.H / "runs/analysis_how_many_pairs_20261223/angles_axis_90deg_2p52.tsv").read_text().splitlines()[1:]]; far = max(abs(x - y) for a, b in zip(V, past) for x, y in zip(a[:6], b[:6])); say(f"  the 6 angles against the table made from the rule alone on 2026-12-23, {min(len(V), len(past))} steps: largest difference {far:.2g} deg"); assert far < 1e-4
    still = [t >= 2 and max(abs(V[t][c] - V[t - 2][c]) for c in RG) < 1e-6 for t in range(len(V))] + [False]; t0 = None; say(f"2 Z1 and Z2 more than 1 deg apart from step {next((t for t, r in enumerate(V) if r[4] > 1), None)}")
    for t, q in enumerate(still):
        if q and t0 is None:
            t0 = t
        if not q and t0 is not None:
            if t - t0 >= STOP:
                m = [max(l) for l in LC]; k = min(range(t0, t), key=lambda x: m[x]); say(f"  rest: steps {t0}..{t - 1}; angles at its first step {' '.join(f'{x:.6f}' for x in V[t0][:4])}; largest |cos| of the 4 angles: 2^{m[t0]:.2f} at step {t0}, smallest 2^{m[k]:.2f} at step {k}, 2^{m[t - 1]:.2f} at step {t - 1}. Z1-Z2 {V[t0][4]:.4f} -> {V[t - 1][4]:.4f}, W1-W2 {V[t0][5]:.4f} -> {V[t - 1][5]:.4f}")
                say("        largest |cos| every 10 steps, log2: " + " ".join(f"{x}:{m[x]:.2f}" for x in range(t0 - t0 % 10, min(t + 10, len(m)), 10)))
            t0 = None
    for a, b in ((0, 48), (49, 170), (270, 500), (501, 750), (751, 1000)):
        x = [r[0] for r in V[a:b + 1]]; y = [abs(V[t][0] - V[t - 1][0]) for t in range(max(a, 1), b + 1)]; say(f"  steps {a}..{b}: Z1-W1 between {min(x):.3f} and {max(x):.3f} deg; mean change per step {sum(y) / len(y):.3f} deg")
    say(f"  last step: angles {' '.join(f'{x:.4f}' for x in V[-1][:6])}, ratios of squares {V[-1][6]:.6f} {V[-1][7]:.6f}"); (OUT / "readout_summary.txt").write_text("\n".join(TXT) + "\n")


if __name__ == "__main__":
    main()
