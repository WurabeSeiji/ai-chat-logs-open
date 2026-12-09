#!/usr/bin/env python3
"""最外ブロック間のばらつき（per_step.tsv の log2_spread_dom）の伸び方を読む。走行の出力フォルダ名を引数に取る。

使い方: python3 analyze_outer_spread_rate_20261209.py n512_H4xH_baseline_case5_20261209 [列の名前]
出力: runs/<フォルダ>/spread_rate.tsv, spread_rate.json
列の名前を付けると（例: log2_diff_p512_p1024）、その列を同じやり方で読み、rate_<列の名前>.tsv / .json に出す。
10 歩ごとの区間の 1 歩あたりの伸びと、τ = 10〜100 の最小二乗の直線。区間の歩数で割るだけで、状態には触らない。
"""
import csv
import json
import math
import sys
from pathlib import Path

D = Path(__file__).resolve().parent / "runs" / sys.argv[1]
COL = sys.argv[2] if len(sys.argv) > 2 else "log2_spread_dom"
STEM = "spread_rate" if COL == "log2_spread_dom" else "rate_" + COL
rows = []
with open(D / "per_step.tsv") as f:
    for r in csv.DictReader(f, delimiter="\t"):
        v = float(r[COL])
        if not math.isnan(v):
            rows.append((int(r["tau"]), v))
d = dict(rows)
out = []
for t0 in range(0, 100, 10):
    t0e = t0 if t0 in d else min(t for t in d if t > t0)
    b = (d[t0 + 10] - d[t0e]) / (t0 + 10 - t0e)
    out.append((t0e, t0 + 10, d[t0e], d[t0 + 10], b, 2.0 ** b))
pts = [(t, v) for t, v in rows if t >= 10]
n = len(pts)
mt = sum(t for t, _ in pts) / n
mv = sum(v for _, v in pts) / n
slope = sum((t - mt) * (v - mv) for t, v in pts) / sum((t - mt) ** 2 for t, _ in pts)
resid = math.sqrt(sum((v - (mv + slope * (t - mt))) ** 2 for t, v in pts) / n)
steps = [b - a for (_, a), (_, b) in zip(rows, rows[1:])]
summary = {
    "run": sys.argv[1], "column": COL,
    "first_tau_with_nonzero_spread": rows[0][0], "log2_at_first": rows[0][1], "log2_at_100": d[100],
    "fit_tau10_to_100": {"bits_per_step": slope, "factor_per_step": 2.0 ** slope, "rms_residual_bits": resid, "n_points": n},
    "single_step_change_bits": {"min": min(steps), "max": max(steps)},
    "steps_from_100_to_log2_zero_at_fit_rate": -d[100] / slope,
    "reference": {"11/9": 11 / 9, "log2(11/9)": math.log2(11 / 9), "log2(3)": math.log2(3)},
    "note": "1 歩ごとの値は上下に振れる（丸めの残りなので）。直線の傾きと延長は目安であって測定ではない。",
}
with open(D / (STEM + ".tsv"), "w") as f:
    f.write("tau_from\ttau_to\tlog2_from\tlog2_to\tbits_per_step\tfactor_per_step\n")
    for o in out:
        f.write("%d\t%d\t%.6f\t%.6f\t%.6f\t%.6f\n" % o)
with open(D / (STEM + ".json"), "w") as f:
    json.dump(summary, f, ensure_ascii=False, indent=1)
for o in out:
    print("tau %d->%d: %.4f bit/step, x%.4f/step" % (o[0], o[1], o[4], o[5]))
print(json.dumps(summary, ensure_ascii=False, indent=1))
