#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""その 2（左に枠・右に位相の置き方）：証明済みの式 u_j′ = Σ_p s_pj u_p u_j u_p を 240 歩進め、5 つの状態の読出しを毎歩の表にする。エンジンの走行はしない。2026-12-25
初期値: lr_lib の phases（BT, BC, BE, BS, BL）。位相 4 つの四元数 16 成分。  精度: 多倍長 2,048 ビットと 4,096 ビットの 2 通り（結果を比べる）。  歩数: 240
大きさの扱い（申告。quat_2 と同じ）: 式は 3 次なので成分は歩ごとに 3 乗で大きくなる。毎歩、成分の最大の大きさが 1 以上 2 未満になるように 2 のべきで割る
  （2 のべきの割り算は丸めを生まない。F(2^-k U) = 2^-3k F(U)（証明 8b）なので、向きと比は変わらない）。割った指数は積み上げて記録する：真の U = 2^e × 表の U、e′ = 3 e + k。
読出し（lr_lib の readout。位相の一斉の取り替えで変わらない量）:
  size_0..3 = 板ごとの大きさの割合 |u_j|² ÷ Σ|u|²      real = 実数成分の割合
  y1..y3    = 位相の虚数部分の向きの広がり（W の固有値の割合、大きい順）。(1, 0, 0) なら向きは 1 つ。虚数部分が無ければ none
  turn_0..3 = 板ごとの角（1 周に対する割合、0〜1/2）
  change    = (size_0..3, real, y1..y3) を並べたものの、前の歩からの変化（差の二乗和の平方根。y が none の歩は size と real だけ）
出力: runs/left_frame_right_phase_20261225/map/map_<状態>_<ビット>bit.tsv、map_summary.txt
使い方: python3 <このファイル> [steps=240]
"""
import importlib, sys
import mpmath as mp
P = importlib.import_module("lr_lib_quaternion_level_left_frame_of_the_table_and_right_phase_of_each_plate_states_step_readouts_20261225"); OUT = P.OUT / "map"; TXT = []
H = ["tau", "exponent_e_true_U_is_2^e_times_the_table", "log2_size_of_the_table_U", "size_0", "size_1", "size_2", "size_3", "real", "y1", "y2", "y3", "turn_0", "turn_1", "turn_2", "turn_3", "change_from_the_previous_step"]


def say(s):
    TXT.append(s); print(s, flush=True)


def run(name, prec, steps):
    mp.mp.prec = prec; U = P.phases(name, prec); e = 0; rows = []; prev = None; f = lambda v: "none" if v is None else mp.nstr(v, 25)
    for tau in range(steps + 1):
        size, real, y, turn = P.readout(U, prec); vec = list(size) + [real] + (list(y) if y else []); tot = mp.sqrt(mp.fsum(c * c for u in U for c in u))
        ch = None if prev is None or len(prev) != len(vec) else mp.sqrt(mp.fsum((a - b) ** 2 for a, b in zip(vec, prev))); prev = vec
        rows.append([tau, e, f(mp.log(tot, 2))] + [f(v) for v in size] + [f(real)] + ([f(v) for v in y] if y else ["none"] * 3) + [f(v) for v in turn] + [f(ch)])
        if tau < steps:
            U = P.step(U); m = max(abs(v) for u in U for v in u)
            if m == 0:
                rows.append([tau + 1, e, "-inf"] + ["none"] * 13); break
            k = int(mp.floor(mp.log(m, 2))); U = [[mp.ldexp(v, -k) for v in u] for u in U]; e = 3 * e + k
    (OUT / f"map_{name}_{prec}bit.tsv").write_text("\t".join(H) + "\n" + "\n".join("\t".join(map(str, r)) for r in rows) + "\n"); return rows


if __name__ == "__main__":
    OUT.mkdir(parents=True, exist_ok=True); steps = next((int(a[6:]) for a in sys.argv[1:] if a.startswith("steps=")), 240); num = lambda v: None if v in ("none", "-inf") else mp.mpf(v)
    for name in P.STATES:
        A = run(name, 2048, steps); B = run(name, 4096, steps); mp.mp.prec = 4096
        worst = max((abs(num(a[c]) - num(b[c])) for a, b in zip(A, B) for c in range(3, 16) if num(a[c]) is not None and num(b[c]) is not None), default=mp.mpf(0)); same_e = all(a[1] == b[1] for a, b in zip(A, B))
        say(f"{name}: steps reached {len(B) - 1 if B[-1][2] != '-inf' else str(B[-1][0]) + ' (U became exactly 0)'}; largest difference between 2,048 and 4,096 bit in the readouts: {mp.nstr(worst, 3)}; exponents equal: {same_e}")
        col = lambda c: [float(r[c]) for r in B if r[c] not in ("none", "-inf")]
        say(f"   over all steps: smallest size of a plate {min(min(col(c)) for c in range(3, 7)):.6f}, largest {max(max(col(c)) for c in range(3, 7)):.6f}; y1 from {min(col(8), default=float('nan')):.6f} to {max(col(8), default=float('nan')):.6f}; y3 from {min(col(10), default=float('nan')):.6f} to {max(col(10), default=float('nan')):.6f}; real from {min(col(7)):.6f} to {max(col(7)):.6f}; largest change in the last 40 steps {max(col(15)[-40:]):.6f}")
        for t in (0, 1, 2, 3, 4, 5, 10, 20, 30, 60, 120, 239, 240):
            if t < len(B) and B[t][3] != "none":
                r = B[t]; sh = lambda v: "none" if v == "none" else f"{float(v):.6f}"; say(f"   tau {t:3d}: size = {sh(r[3])} {sh(r[4])} {sh(r[5])} {sh(r[6])} | real {sh(r[7])} | y = {sh(r[8])} {sh(r[9])} {sh(r[10])} | turn = {sh(r[11])} {sh(r[12])} {sh(r[13])} {sh(r[14])} | change {sh(r[15])}")
    (OUT / "map_summary.txt").write_text("\n".join(TXT) + "\n")
