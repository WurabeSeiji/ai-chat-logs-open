#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""段階 0（その 2、四元数版）：証明済みの式 Q′ = (2 S − t) C Q を 240 歩進め、5 つの状態の読出しを毎歩の表にする。エンジンの走行はしない。2026-12-25
計画: 実験計画_四元数版_…_20261225.md（6 節の予想 2〜4、7 節の段階 0）
初期値: quat_lib の plates（HT, HC, HE, HS, HL）。板 4 枚の四元数 16 成分。  精度: 多倍長 2,048 ビットと 4,096 ビットの 2 通り（結果を比べる）。  歩数: 240
大きさの扱い（申告）: 式は 3 次なので成分は歩ごとに 3 乗で大きくなる。毎歩、成分の最大の大きさが 1 以上 2 未満になるように 2 のべきで割る
  （2 のべきの割り算は丸めを生まない。F(2^-k Q) = 2^-3k F(Q) なので、向きと比は変わらない）。割った指数は積み上げて記録する：真の Q = 2^e × 表の Q、e′ = 3 e + k。
読出し（quat_lib の gram_readout。基底によらない量）:
  x1..x4 = G = QᵀQ の固有値の割合（大きい順）。(1,0,0,0) なら板が全部同じ四元数の実数倍（複素数的）、(1/4,…) なら直交する枠（積表的）
  a1..a4 = 実数の向きの位置 α²（固有値の順。和は、G が階数 4 なら 1）。固有値が無い所は none
  change = 大きさでそろえた G / tr G の、前の歩からの変化（成分の差の二乗和の平方根）。板どうしの関係が動いた量
  from_start = 同じく、始めの G / tr G からの差
  注意：固有値が近いとき、a は個別には意味を持たない（近い組は和で読む）。固有値の順番（大きい順）は読む側の選択。
出力: runs/quaternion_level_20261225/stage_0/map_<状態>_<ビット>bit.tsv、map_summary.txt
使い方: python3 <このファイル> [steps=240]
"""
import importlib, sys
import mpmath as mp
P = importlib.import_module("quat_lib_quaternion_level_plates_as_left_multiplication_states_and_the_step_of_four_plates_20261225"); OUT = P.OUT / "stage_0"; TXT = []


def say(s):
    TXT.append(s); print(s, flush=True)


def run(name, prec, steps):
    mp.mp.prec = prec; Q = P.plates(name, prec); e = 0; rows = []; G0 = prev = None; f = lambda v: "none" if v is None else mp.nstr(v, 25)
    for tau in range(steps + 1):
        lam, x, al, G = P.gram_readout(Q, prec); G0 = G0 or G; d = lambda A, B: mp.sqrt(mp.fsum((A[i][j] - B[i][j]) ** 2 for i in range(4) for j in range(4)))
        size = mp.sqrt(mp.fsum(lam)); rows.append([tau, e, f(mp.log(size, 2)) if size else "-inf"] + [f(v) for v in x] + [f(v) for v in al] + [f(d(G, prev)) if prev else "none", f(d(G, G0))]); prev = G
        if tau < steps:
            Q = P.step(Q); m = max(abs(v) for q in Q for v in q)
            if m == 0:
                rows.append([tau + 1, e, "-inf"] + ["none"] * 10); break
            k = int(mp.floor(mp.log(m, 2))); Q = [[mp.ldexp(v, -k) for v in q] for q in Q]; e = 3 * e + k
    H = ["tau", "exponent_e_true_Q_is_2^e_times_the_table", "log2_size_of_the_table_Q", "x1", "x2", "x3", "x4", "a1", "a2", "a3", "a4", "change_from_the_previous_step", "distance_from_the_start"]
    (OUT / f"map_{name}_{prec}bit.tsv").write_text("\t".join(H) + "\n" + "\n".join("\t".join(map(str, r)) for r in rows) + "\n"); return rows


if __name__ == "__main__":
    OUT.mkdir(parents=True, exist_ok=True); steps = next((int(a[6:]) for a in sys.argv[1:] if a.startswith("steps=")), 240); num = lambda v: None if v in ("none", "-inf") else mp.mpf(v)
    for name in P.STATES:
        A = run(name, 2048, steps); B = run(name, 4096, steps); mp.mp.prec = 4096
        worst = max((abs(num(a[c]) - num(b[c])) for a, b in zip(A, B) for c in range(3, 13) if num(a[c]) is not None and num(b[c]) is not None), default=mp.mpf(0)); same_e = all(a[1] == b[1] for a, b in zip(A, B))
        say(f"{name}: steps reached {len(B) - 1 if B[-1][2] != '-inf' else str(B[-1][0]) + ' (Q became exactly 0)'}; largest difference between 2,048 and 4,096 bit in x, a, change, distance: {mp.nstr(worst, 3)}; exponents equal: {same_e}")
        for t in (0, 1, 2, 3, 4, 5, 10, 20, 30, 60, 120, 239, 240):
            if t < len(B) and B[t][3] != "none":
                r = B[t]; sh = lambda v: "none" if v == "none" else f"{float(v):.6f}"; say(f"   tau {t:3d}: x = {sh(r[3])} {sh(r[4])} {sh(r[5])} {sh(r[6])} | a = {sh(r[7])} {sh(r[8])} {sh(r[9])} {sh(r[10])} | change {sh(r[11])} | from start {sh(r[12])}")
    (OUT / "map_summary.txt").write_text("\n".join(TXT) + "\n")
