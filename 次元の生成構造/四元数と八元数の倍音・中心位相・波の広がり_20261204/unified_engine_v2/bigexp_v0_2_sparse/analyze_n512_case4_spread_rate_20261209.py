#!/usr/bin/env python3
"""4 件目（O8 ⊗ 論文 1 の ε=0.10 の初期値）: 最外 64 ブロック間のばらつきの伸び方を per_step.tsv から読む。

入力: runs/n512_O8x_paper1_eps010_uniform_product_case4_20261209/per_step.tsv（log2_spread_dom の列）
出力: 同じ場所の spread_rate.tsv, spread_rate.json
区間の歩数で割って 1 歩あたりの伸びを出すだけ。最小二乗の直線も 1 本引く（τ = 10〜100）。状態には触らない。
"""
import csv
import json
import math
from pathlib import Path

D = Path(__file__).resolve().parent / "runs" / "n512_O8x_paper1_eps010_uniform_product_case4_20261209"
rows = []
with open(D / "per_step.tsv") as f:
    for r in csv.DictReader(f, delimiter="\t"):
        v = float(r["log2_spread_dom"])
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
    "first_tau_with_nonzero_spread": rows[0][0], "log2_at_first": rows[0][1], "log2_at_100": d[100],
    "fit_tau10_to_100": {"bits_per_step": slope, "factor_per_step": 2.0 ** slope, "rms_residual_bits": resid, "n_points": n},
    "single_step_change_bits": {"min": min(steps), "max": max(steps)},
    "reference": {"11/9": 11 / 9, "log2(11/9)": math.log2(11 / 9), "case1_overall_factor": 1.2188954130631895},
    "note": "1 歩ごとの値は上下に大きく振れる（丸めの残りなので）。直線の傾きは目安。",
}
with open(D / "spread_rate.tsv", "w") as f:
    f.write("tau_from\ttau_to\tlog2_from\tlog2_to\tbits_per_step\tfactor_per_step\n")
    for o in out:
        f.write("%d\t%d\t%.6f\t%.6f\t%.6f\t%.6f\n" % o)
with open(D / "spread_rate.json", "w") as f:
    json.dump(summary, f, ensure_ascii=False, indent=1)
for o in out:
    print("tau %d->%d: %.4f bit/step, x%.4f/step" % (o[0], o[1], o[4], o[5]))
print(json.dumps(summary, ensure_ascii=False, indent=1))
