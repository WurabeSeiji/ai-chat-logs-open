#!/usr/bin/env python3
"""O8⊗H の無摂動基準走行: 最外 64 ブロック間のばらつき (丸めの残り) の伸び方を blocks.tsv から読む。

入力: runs/n512_built_background_O8xH_baseline_20261209/blocks.tsv
出力: 同じ場所の spread_rate.tsv, spread_rate.json
割り算は「区間の歩数で割って 1 歩あたりの伸びを出す」ことだけ。状態には触らない。
"""
import csv
import json
import math
from pathlib import Path

D = Path(__file__).resolve().parent / "runs" / "n512_built_background_O8xH_baseline_20261209"
rows = []
with open(D / "blocks.tsv") as f:
    for r in csv.DictReader(f, delimiter="\t"):
        if r["log2_of_spread"] != "None":
            rows.append((int(r["tau"]), float(r["log2_of_spread"])))

out = []
for (t0, l0), (t1, l1) in zip(rows, rows[1:]):
    bits = (l1 - l0) / (t1 - t0)
    out.append((t0, t1, l0, l1, bits, 2.0 ** bits))
(t0, l0), (t1, l1) = rows[0], rows[-1]
bits_all = (l1 - l0) / (t1 - t0)
summary = {
    "first": {"tau": t0, "log2_of_spread": l0},
    "last": {"tau": t1, "log2_of_spread": l1},
    "bits_per_step_overall": bits_all,
    "factor_per_step_overall": 2.0 ** bits_all,
    "reference_log2_11_over_9": math.log2(11 / 9),
    "reference_11_over_9": 11 / 9,
    "steps_from_last_to_log2_zero_at_overall_rate": -l1 / bits_all,
    "note": "5 点・4 区間だけ。区間ごとの値はそろっていない。延長は目安であって測定ではない。",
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
