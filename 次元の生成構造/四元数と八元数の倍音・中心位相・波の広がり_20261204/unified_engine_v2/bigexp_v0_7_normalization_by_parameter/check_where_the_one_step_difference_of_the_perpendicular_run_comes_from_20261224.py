#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""軸が直角の粒 2 つの走行で、1 歩ずつの照合の差が丸め 2^-12288 より大きい歩はどこか、理由は何か。2026-12-24
歩ごとに書くもの（log2）: 1 歩の式との差 ÷ 全体の大きさ ／ 塊の中の「四元数で書けない成分」（式は 0、丸めだけで生じる）÷ 全体 ／ 行きの塊の大きさ ÷ 帰りの塊の大きさ ／ 1 歩での大きさの縮み |T'| ÷ (|Z|²|W| と |W|²|Z| の大きい方)。
書けない成分が原因なら、差はその成分とともに歩を追って育つ。桁落ちが原因なら、縮みの大きい歩だけで大きい。
出力: runs/two_pairs_perpendicular_axes_every_step_20261224/check_one_step_difference.tsv
"""
import importlib
import mpmath as mp
O = importlib.import_module("readout_two_pairs_with_perpendicular_axes_rest_and_restart_against_the_exact_rule_every_step_20261224"); C, R, dot, sc = O.C, O.R, O.dot, O.sc
big = lambda D: mp.sqrt(sum(v * v for v in D.values())); S = C.verified(O.D); mp.mp.prec = R.PREC + 1024; lg = lambda v: float(mp.log(v, 2)) if v else float("-inf"); nxt = None; s0 = 1; rows = []
for t in range(R.STEPS + 1):
    E, T = C.lines(S[t]); Y = {q: mp.ldexp(mp.mpf(v), h + E) for q, (v, h) in T.items()}; b = big(Y); U = O.take(Y, s0, t); zz, ww = [U[0], U[4]], [U[2], U[6]]; X = O.put(zz, ww, s0, t); off = max(abs(X[q] - Y.get(q, 0)) for q in X) / b; Zn, Wn = mp.sqrt(sum(dot(a, a) for a in zz)), mp.sqrt(sum(dot(a, a) for a in ww))
    d = max(abs(nxt[q] - Y.get(q, 0)) for q in nxt) / b if nxt else 0; shrink = b / scale if nxt else 1
    rows.append((t, lg(d), lg(off), lg(Zn / Wn), lg(shrink))); z2, w2 = O.quat(zz, ww); nxt = O.put([sc(2, q) for q in z2], [sc(2, q) for q in w2], -s0, t + 1); scale = max(Zn * Zn * Wn, Wn * Wn * Zn); s0 = -s0
(O.OUT / "check_one_step_difference.tsv").write_text("tau\tlog2_one_step_difference\tlog2_part_not_a_quaternion\tlog2_size_Z_over_W\tlog2_shrink\n" + "\n".join("\t".join(f"{x:.8g}" for x in r) for r in rows) + "\n")
for r in rows[::50] + sorted(rows[1:], key=lambda r: -r[1])[:6]:
    print("step %4d  one-step diff 2^%.1f  not-a-quaternion part 2^%.1f  Z/W 2^%.2f  shrink 2^%.2f" % r)
