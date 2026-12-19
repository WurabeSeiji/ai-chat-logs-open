#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""読出し：長さ 32 の巡回の走行（5,000 歩）で、16 歩の軌道と同期していない量を読む。2026-12-19

入力（どれも保存済み。新しい走行はしない）:
  (1) 走行の毎歩の記録 trajectory.tsv（本番・対照）の norm_log2（エンジンが共通の指数 E を外したあとのノルムの log2）と E_bitlen
  (2) results/readout_n64_cycle_of_32_index_pairs_j_in_pair_0_three_neighbours_times_1_plus_eps_log2_magnitude_of_every_array_along_the_ring_relative_to_the_reference_run_per_step_20261219.tsv
      （配列 a ごとの d = log2|x|（変更）− log2|x|（基準）の 8 マスの平均・最大・最小。基準の走行は全マスが同じ大きさ）
読むもの:
  A. x_τ = norm_log2 の小数部分が「3 倍して 1 で割った余り」で進むか。r_τ = (x_{τ+1} − 3 x_τ) を 1 で割った余り（0〜1）を書く。
     r が一定なら、全体の大きさの log2 は L → 3L + 定数 で進み、小数部分は 3 倍写像に従う。
  B. 残った配列（d の平均が最大の配列）と、半周先の相棒（a+16）について、歩ごとに
       gap = d(残った配列) − d(相棒)、  spread = 残った配列の 8 マスの d の最大 − 最小
     を 12 桁で書き、τ を 16 で割った余りごとに並べる（同期していれば同じ余りで同じ値になる）。
  割り算は無い（log2 の差と、1 で割った余りだけ）。乱数は使わない。
出力: results/<このファイル名>_A.tsv、_B.tsv、.txt
使い方: python3 このファイル
"""
import collections
import pathlib
import mpmath
mpmath.mp.prec = 200
HERE = pathlib.Path(__file__).resolve().parent
RUN = HERE / "unified_engine_v2" / "bigexp_v0_4_sparse_seed_every_step" / "runs" / "n64_cycle_of_32_index_pairs_j_in_pair_0_three_neighbours_of_one_cell_times_1_plus_eps_different_or_equal_along_i_j_k_with_reference_20261219"
RING = HERE / "results" / "readout_n64_cycle_of_32_index_pairs_j_in_pair_0_three_neighbours_times_1_plus_eps_log2_magnitude_of_every_array_along_the_ring_relative_to_the_reference_run_per_step_20261219.tsv"
NAMES = ["different_eps_i_1over16__j_1over32__k_1over64", "equal_eps_1over16_on_i_j_k"]
OUT = HERE / "results" / pathlib.Path(__file__).stem
txt, rowsA, rowsB = [], [], []

for name in NAMES:
    txt.append(f"== {name}")
    lines = (RUN / name / "trajectory.tsv").read_text().splitlines()
    head = lines[0].split("\t")
    ix, ie = head.index("norm_log2"), head.index("E_bitlen")
    x = [mpmath.mpf(l.split("\t")[ix]) for l in lines[1:]]
    r = []
    for t in range(len(x) - 1):
        v = x[t + 1] - 3 * x[t]
        v = v - mpmath.floor(v)
        r.append(v)
        rowsA.append((name, t, mpmath.nstr(x[t], 17), lines[1 + t].split("\t")[ie], mpmath.nstr(v, 12)))
    txt.append("  A. r = (x(tau+1) - 3 x(tau)) mod 1, x = norm_log2")
    txt.append("     tau 0..24: " + " ".join(mpmath.nstr(v, 6) for v in r[:25]))
    for lo, hi in ((13, 100), (100, 1000), (1000, 5000)):
        seg = r[lo:hi]
        c = collections.Counter(mpmath.nstr(v, 6) for v in seg)
        txt.append(f"     tau {lo}..{hi - 1}: min {mpmath.nstr(min(seg), 12)}  max {mpmath.nstr(max(seg), 12)}  most frequent values (6 digits): " + ", ".join(f"{k} x{n}" for k, n in c.most_common(6)))
    txt.append("     x at tau 100..115: " + " ".join(mpmath.nstr(v, 6) for v in x[100:116]))

d = collections.defaultdict(dict)
for line in RING.read_text(encoding="utf-8").splitlines()[1:]:
    run, tau, a, jp, kp, mean, mx, mn = line.split("\t")
    d[(run, int(tau))][int(a)] = (mpmath.mpf(mean), mpmath.mpf(mx), mpmath.mpf(mn))
for name in NAMES:
    txt.append(f"== {name}")
    txt.append("  B. remaining array (largest mean d), partner at a+16: gap = d(remaining) - d(partner), spread = max - min of d over the 8 cells of the remaining array")
    by = collections.defaultdict(list)
    for (run, tau), prof in sorted(d.items()):
        if run != name or tau < 13:
            continue
        a = max(prof, key=lambda q: prof[q][0])
        b = (a + 16) % 32
        others = [prof[q][0] for q in prof if q not in (a, b)]
        gap, spread = prof[a][0] - prof[b][0], prof[a][1] - prof[a][2]
        rowsB.append((name, tau, tau % 16, a, mpmath.nstr(prof[a][0], 15), mpmath.nstr(gap, 15), mpmath.nstr(spread, 15), mpmath.nstr(prof[a][0] - max(others), 15), mpmath.nstr(prof[a][0] - min(others), 15)))
        by[tau % 16].append((tau, a, gap, spread))
    for res in sorted(by):
        s = by[res]
        txt.append(f"     tau mod 16 = {res:2d}: array a = {sorted({q[1] for q in s})}  gap: " + "  ".join(f"{q[0]}:{mpmath.nstr(q[2], 12)}" for q in s[:4] + s[-3:]))
        txt.append(f"                      spread: " + "  ".join(f"{q[0]}:{mpmath.nstr(q[3], 12)}" for q in s[:4] + s[-3:]))
with open(str(OUT) + "_A.tsv", "w", encoding="utf-8") as f:
    f.write("run\ttau\tnorm_log2\tE_bitlen\tr_mod_1\n")
    for row in rowsA:
        f.write("\t".join(str(v) for v in row) + "\n")
with open(str(OUT) + "_B.tsv", "w", encoding="utf-8") as f:
    f.write("run\ttau\ttau_mod_16\tremaining_array_a\td_remaining\tgap_to_partner\tspread_inside_remaining\td_remaining_minus_max_of_other_30\td_remaining_minus_min_of_other_30\n")
    for row in rowsB:
        f.write("\t".join(str(v) for v in row) + "\n")
pathlib.Path(str(OUT) + ".txt").write_text("\n".join(txt) + "\n", encoding="utf-8")
print("\n".join(txt))
