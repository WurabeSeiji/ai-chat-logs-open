#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""軸が直角の粒 2 つ、6,000 歩の走行の読出し。2 粒は離れるか、また近づくか。2026-12-24
1 照合（全部の歩、全部の席）: 式だけで始めから進めた状態と比べる（比と大きさ）。粒の外の席に値があるか。四元数で書けない成分の大きさ。
2 角（走行の状態だけから）: z_m と conj(w_n) の角 4 つ、z どうし、w どうし、強さの比。
   ずれ = 180° − (Z1–Z2 の角)。0° なら正反対、180° なら同じ向き。どちらも、板の符号を除けば粒 1 つに読み替えられる向き。近さ = min(ずれ, 180° − ずれ)。
   休み = 4 つの角が 2 歩前から 1e-6 度以上動かない状態が 50 歩以上。
3 塊の中の乱れの育ち: 100 歩ごとに新しく入れた乱れの、いちばん育つ向きの 100 歩分の育ち（1 次。写像と「崩れ」の数え方は analysis_growth_of_a_small_disturbance_inside_…py と同じ）。
8 つの区間に分けて並列に計算する。式の状態は、どの区間でも 0 歩目から進める。
出力: runs/two_pairs_perpendicular_axes_6000_steps_20261224/readout_angles.tsv、readout_growth_per_100_steps.tsv、readout_summary.txt
"""
import importlib
from multiprocessing import Pool
import mpmath as mp
import numpy as np
R6K = importlib.import_module("run_1_two_pairs_with_perpendicular_axes_difference_2p52_none_every_step_0_to_6000_12288_bit_20261224"); G = importlib.import_module("analysis_growth_of_a_small_disturbance_inside_the_blocks_of_one_pair_and_two_pairs_first_order_proof_and_check_against_the_engine_20261224"); RD, C, RUN = G.RD, G.C, G.RUN
OUT, STEPS, W = R6K.OUT, R6K.STEPS, 100; D = OUT / f"none__{RUN.CASE}"; dot, conj, RG = RD.dot, RD.conj, range(4); PARTS = 8; TXT = []


def say(s):
    TXT.append(s); print(s, flush=True)


def part(k):
    a, b = k * STEPS // PARTS // W * W, (k + 1) * STEPS // PARTS // W * W; prec = RUN.PREC; mp.mp.prec = prec + 1024; f = lambda q: mp.mpf(q.numerator) / q.denominator; n = lambda v: mp.sqrt(dot(v, v)); big = lambda X: mp.sqrt(sum(v * v for v in X.values())); lg = lambda v: float(mp.log(v, 2)) if v else float("-inf"); deg = lambda c: float(mp.degrees(mp.acos(max(-1, min(1, c)))))
    z, w, s0 = [[f(c) for c in q] for q in RUN.Z], [[f(c) for c in q] for q in RUN.W], 1; rows, gr, X, last = [], [], None, None
    for t in range(b + 1):
        z1, w1 = RD.quat(z, w); z1, w1 = [RD.sc(2, q) for q in z1], [RD.sc(2, q) for q in w1]
        if t >= a:
            if t < b or b == STEPS:
                E, T = C.lines(D / "states" / f"state_tau_{t:06d}.tri2"); Y = {q: mp.ldexp(mp.mpf(v), h + E) for q, (v, h) in T.items()}; F = RD.put(z, w, s0, t); p, q_ = big(F), big(Y); out = sum(q not in F for q in Y); U = RD.take(Y, s0, t); zz, ww = [U[0], U[4]], [U[2], U[6]]; H = RD.put(zz, ww, s0, t)
                rat = max(abs(F[q] / p - Y.get(q, 0) / q_) for q in F); off = max(abs(H[q] - Y.get(q, 0)) for q in H) / q_
                rows.append([t] + [deg(dot(zz[i], conj(ww[j])) / n(zz[i]) / n(ww[j])) for i in (0, 1) for j in (0, 1)] + [deg(dot(zz[0], zz[1]) / n(zz[0]) / n(zz[1])), deg(dot(ww[0], ww[1]) / n(ww[0]) / n(ww[1])), float(dot(zz[1], zz[1]) / dot(zz[0], zz[0])), float(dot(ww[1], ww[1]) / dot(ww[0], ww[0])), lg(rat), lg(abs(q_ / p - 1)), lg(off), out])
            nn = lambda V: mp.sqrt(sum(c * c for v in V for c in v) / 2); x, y = nn(z), nn(w); g = (float(nn(z1) / (y * y * x)), float(nn(w1) / (x * x * y))); V, N, J = G.step([[float(c / x) for c in q] for q in z], [[float(c / y) for c in q] for q in w], s0, g)
            if last is not None:
                K = N.T @ last[1] @ last[0]; X = K if X is None else K @ X; c = np.linalg.norm(X, 2); size += float(np.log2(c)); X /= c
            if (t - a) % W == 0:
                gr += [(t - W, size)] if t > a else []; X, size = None, 0.0
            last = N, J
        z, w, s0 = z1, w1, -s0
    return rows, gr


def main():
    S = C.verified(D); assert sorted(S) == list(range(STEPS + 1)); say(f"1 {len(S)} saved steps, sha256 of every state file agrees")
    with Pool(PARTS) as p:
        q = p.map(part, range(PARTS))
    V, gr = [r for a, _ in q for r in a], [r for _, b in q for r in b]; assert [r[0] for r in V] == list(range(STEPS + 1)) and [r[0] for r in gr] == list(range(0, STEPS, W))
    (OUT / "readout_angles.tsv").write_text("tau\tZ1_W1\tZ1_W2\tZ2_W1\tZ2_W2\tZ1_Z2\tW1_W2\tratio_of_squares_Z\tratio_of_squares_W\tlog2_rule_ratio\tlog2_rule_size\tlog2_not_a_quaternion\tseats_outside\n" + "\n".join("\t".join(f"{x:.12g}" for x in r) for r in V) + "\n"); (OUT / "readout_growth_per_100_steps.tsv").write_text("from_step\tlog2_largest_growth_in_100_steps\n" + "\n".join(f"{t}\t{x:.6f}" for t, x in gr) + "\n")
    say(f"  rule from step 0 against the run, largest: ratios 2^{max(r[9] for r in V):.0f}, size 2^{max(r[10] for r in V):.0f}; part not of the quaternion form at most 2^{max(r[11] for r in V):.0f}, at the last step 2^{V[-1][11]:.0f}; values outside the pairs {sum(r[12] for r in V)}"); assert max(r[9] for r in V) < -100 and not sum(r[12] for r in V)
    off = [180 - r[5] for r in V]; near = [min(x, 180 - x) for x in off]; say(f"2 180 - (Z1-Z2) every 100 steps: " + " ".join(f"{t}:{off[t]:.1f}" for t in range(0, STEPS + 1, W)))
    ep, t0 = [], None
    for t, x in enumerate(near + [999]):
        if x < 20 and t0 is None:
            t0 = t
        if x >= 20 and t0 is not None:
            ep.append((t0, t - 1)); t0 = None
    say("  steps with the two pairs within 20 deg of one line (0 or 180): " + ", ".join(f"{x}..{y} (nearest {min(near[x:y + 1]):.4g} at {min(range(x, y + 1), key=lambda s: near[s])}, {'opposite' if off[(x + y) // 2] < 90 else 'same'})" for x, y in ep if y - x >= 5)); say(f"  largest |(Z1-Z2) - (W1-W2)| from step 450: {max(abs(r[5] - r[6]) for r in V[450:]):.4g} deg; ratio of squares W2/W1 from step 450 {min(r[8] for r in V[450:]):.5f}..{max(r[8] for r in V[450:]):.5f}, Z2/Z1 {min(r[7] for r in V[450:]):.7f}..{max(r[7] for r in V[450:]):.7f}")
    still = [t >= 2 and max(abs(V[t][c] - V[t - 2][c]) for c in range(1, 5)) < 1e-6 for t in range(len(V))] + [False]; rest, t0 = [], None
    for t, x in enumerate(still):
        if x and t0 is None:
            t0 = t
        if not x and t0 is not None:
            rest += [(t0, t - 1, [round(c, 3) for c in V[t0][1:5]])] if t - t0 >= 50 else []; t0 = None
    say(f"  rests of 50 steps or more: {rest}"); say("  mean change of Z1-W1 per step, every 500 steps: " + " ".join(f"{a}:{np.mean([abs(V[t][1] - V[t - 1][1]) for t in range(a + 1, a + 501)]):.1f}" for a in range(0, STEPS, 500)))
    say("3 largest growth in 100 steps (log2; x3 every step is 158.5) of a disturbance inside the blocks put in at step: " + " ".join(f"{t}:{x:.1f}" for t, x in gr)); (OUT / "readout_summary.txt").write_text("\n".join(TXT) + "\n")


if __name__ == "__main__":
    main()
