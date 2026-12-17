#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""読出し：3 通りの展開（添字 i・j・k）の 2 番目の特異値の割合のうち、いちばん大きいもの。2026-12-17

経緯: 論文『毎歩シード』の表 4-3・4-4・4-5 と図 4-5 は、添字 i の展開の 2 番目の特異値の割合だけを書いて「3 つのベクトルの積」と判定していた。
  XSci の AI 査読（Reviewer3、12/17、指摘 13）は、1 つの展開で 2 番目が 0 でも、ほかの 2 つの展開では階数が 1 と限らないと指摘した。
  3 通りの展開の値は 12/15 の読出しがすでに保存している。ここではその tsv を読み、走行と歩ごとに 3 通りの最大を並べる。新しい計算はしない。
入力: results/readout_seed_every_step_singular_values_of_the_three_unfoldings_n8_n64_20261215.tsv
出力: results/readout_seed_every_step_second_singular_value_share_largest_of_the_three_unfoldings_20261217.tsv / .txt
"""
import csv
import pathlib

HERE = pathlib.Path(__file__).resolve().parent
SRC = HERE / "results" / "readout_seed_every_step_singular_values_of_the_three_unfoldings_n8_n64_20261215.tsv"
OUT = HERE / "results" / "readout_seed_every_step_second_singular_value_share_largest_of_the_three_unfoldings_20261217"

rows = list(csv.DictReader(open(SRC, encoding="utf-8"), delimiter="\t"))
g = {}
for r in rows:
    g.setdefault((r["run"], r["N"], r["precision_bits"], int(r["step"])), {})[r["unfolding"]] = float(r["share_s2"])
T = ["run\tN\tprecision_bits\tstep\tshare_s2_unfolding_i\tlargest_share_s2_of_the_three\twhich"]
last = {}
for key, d in g.items():
    assert len(d) == 3, (key, d)
    ki = [k for k in d if k.endswith("i")][0]
    w = max(d, key=d.get)
    T.append("\t".join(map(str, key)) + f"\t{d[ki]:.3e}\t{d[w]:.3e}\t{w}")
    run = key[:3]
    if run not in last or key[3] > last[run][0]:
        last[run] = (key[3], d[ki], d[w], w)
prod_i = [(r, v) for r, v in last.items() if v[1] < 1e-9]
worst = max(prod_i, key=lambda x: x[1][2])
L = [f"走行 {len(last)} 本（保存した最後の歩で比べる）。",
     f"添字 i の展開で 2 番目の特異値の割合が 1e-9 より小さい走行: {len(prod_i)} 本。",
     f"そのうち、3 通りの最大が 1e-9 以上の走行: {sum(1 for _, v in prod_i if v[2] >= 1e-9)} 本。",
     f"3 通りの最大がいちばん大きい走行: {worst[0]}  step {worst[1][0]}  i: {worst[1][1]:.3e}  最大: {worst[1][2]:.3e}（{worst[1][3]}）", ""]
for r, v in sorted(last.items()):
    L.append(f"{r[0]:60s} {r[2]:>4s} ビット  step {v[0]:6d}  i: {v[1]:.3e}  3 通りの最大: {v[2]:.3e}（{v[3]}）")
OUT.with_suffix(".tsv").write_text("\n".join(T) + "\n", encoding="utf-8")
OUT.with_suffix(".txt").write_text("\n".join(L) + "\n", encoding="utf-8")
print("\n".join(L[:4]))
