#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""読出し：びっちり詰めた 8×8×8 の 4 万歩の走行のうち、種が 3 つとも同じ 3 本（1/16・1/32・1/64）を、ε×τ が同じ点どうしで比べる。2026-12-19

問い: 変位が u = ε^p F(ετ) の形なら、同じ p の成分どうしの比からは ε が消える。系の内部で比しか読めない観測者には種の大きさ ε が分からないことになる。
  それを保存済みの読出しで確かめる。新しい走行はしない。
入力: results/readout_n8_packed_8x8x8_long_run_to_40000_…_static_swing_moving_parts_along_i_j_k_and_their_turning_points_20261219.tsv（15 桁。同じ日の読出しの出力）
  equal_eps_1over16_on_i_j_k の τ = t、equal_eps_1over32_on_i_j_k の τ = 2t、equal_eps_1over64_on_i_j_k の τ = 4t を並べる（t = 20, 40, …, 3,840。状態が変わる歩 3,860・7,700・15,420 より前）。
  表の τ は偶数歩で、「次の歩」の列は τ+1 の値。2t+1 と 2(t+1) の違いはそのまま残る（歩の偶奇は合わせてある）。
読むもの（表の各列 v について）:
  p1 = log2|v(1/16, t) / v(1/32, 2t)|、p2 = log2|v(1/32, 2t) / v(1/64, 4t)|  … ε の何乗か
  P = p1 の中央値を丸めた整数。r1 = v(1/16,t) / (2^P v(1/32,2t)) − 1、r2 = v(1/32,2t) / (2^P v(1/64,4t)) − 1 … ε^P を除いたあとに残る違い
  r1/r2 … 残りが ε に比例なら 2、ε² に比例なら 4
  割り算と log2 はこの読出しの中だけ。乱数は使わない。値が 0 を通る点の近くでは比が暴れるので、中央値と 10%・90% の点で要約する（全点は tsv にある）。
出力: results/<このファイル名>.tsv（全点）、.txt（要約）
使い方: python3 このファイル
"""
import math, pathlib, statistics
HERE = pathlib.Path(__file__).resolve().parent
SRC = HERE / "results" / "readout_n8_packed_8x8x8_long_run_to_40000_three_neighbours_times_1_plus_eps_displacement_at_even_and_next_step_every_20_steps_static_swing_moving_parts_along_i_j_k_and_their_turning_points_20261219.tsv"
OUT = HERE / "results" / pathlib.Path(__file__).stem
RUNS = ("equal_eps_1over16_on_i_j_k", "equal_eps_1over32_on_i_j_k", "equal_eps_1over64_on_i_j_k")
T_MAX = 3840


def load():
    data, cols = {}, None
    with open(SRC, encoding="utf-8") as f:
        cols = f.readline().rstrip("\n").split("\t")
        for line in f:
            x = line.rstrip("\n").split("\t")
            if x[0] in RUNS:
                data[(x[0], int(x[1]))] = x
    return cols, data


def q(v, frac):
    s = sorted(v)
    return s[min(len(s) - 1, int(frac * len(s)))]


def main():
    cols, data = load()
    use = [c for c in cols[6:]]
    ts = list(range(20, T_MAX + 1, 20))
    txt, rows = [f"t = 20 .. {T_MAX} ({len(ts)} points).  v16 = run 1/16 at tau=t, v32 = run 1/32 at tau=2t, v64 = run 1/64 at tau=4t", ""], []
    txt.append(f"{'column':24s} {'P':>2s}  {'p1 median [10%,90%]':>34s}  {'p2 median':>10s}  {'|r1| median':>11s} {'|r2| median':>11s} {'r1/r2 median [10%,90%]':>30s}")
    for c in use:
        k = cols.index(c)
        p1s, p2s, trip = [], [], []
        for t in ts:
            a, b, d = (float(data[(RUNS[0], t)][k]), float(data[(RUNS[1], 2 * t)][k]), float(data[(RUNS[2], 4 * t)][k]))
            if a == 0 or b == 0 or d == 0:
                continue
            p1s.append(math.log2(abs(a / b))); p2s.append(math.log2(abs(b / d))); trip.append((t, a, b, d))
        if not trip:
            txt.append(f"{c:24s}  all zero"); continue
        P = round(statistics.median(p1s))
        r1s, r2s, rr = [], [], []
        for (t, a, b, d), p1, p2 in zip(trip, p1s, p2s):
            r1, r2 = a / (2 ** P * b) - 1, b / (2 ** P * d) - 1
            r1s.append(r1); r2s.append(r2)
            if r2 != 0:
                rr.append(r1 / r2)
            rows.append((c, t, a, b, d, p1, p2, r1, r2))
        txt.append(f"{c:24s} {P:2d}  {statistics.median(p1s):10.6f} [{q(p1s, .1):9.5f},{q(p1s, .9):9.5f}]  {statistics.median(p2s):10.6f}  "
                   f"{statistics.median([abs(x) for x in r1s]):11.3e} {statistics.median([abs(x) for x in r2s]):11.3e} {statistics.median(rr):9.4f} [{q(rr, .1):8.4f},{q(rr, .9):8.4f}]")
    with open(str(OUT) + ".tsv", "w", encoding="utf-8") as f:
        f.write("column\tt\tv_1over16_at_t\tv_1over32_at_2t\tv_1over64_at_4t\tp1\tp2\tr1\tr2\n")
        for r in rows:
            f.write("\t".join([r[0], str(r[1])] + [repr(x) for x in r[2:]]) + "\n")
    pathlib.Path(str(OUT) + ".txt").write_text("\n".join(txt) + "\n", encoding="utf-8")
    print("\n".join(txt))


if __name__ == "__main__":
    main()
