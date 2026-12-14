#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
揺れの区間(τ=40〜340)の読出し(追加分)：
  (1) 3 つの大きい区画の位相差 x の関係（同じ値か、鏡像 1-x か）
  (2) x が 1/4・3/4 の近くにある歩と、0・1/2 の近くにある歩での c の統計
  (3) c が深い順に 15 歩と、そのときの x

入力：results/readout_wobble_pair_blocks_and_phase_tripling_20261214_per_step.tsv
      （readout_wobble_pair_blocks_and_phase_tripling_20261214.py の出力）
出力：results/readout_wobble_c_by_phase_band_and_block_mirror_20261214.txt / .json

新しい走行はしない。乱数・正規化・割り算は使わない（平均を取る割り算だけ）。
x = (arg ξ₊ − arg ξ₋)/2π （区画の添字の対 (1,0,1) で読んだ値が x_diff、
(2,0,2) が x_diff_m2、(3,0,3) が x_diff_m3）。
"""
import csv
import json
import os
import statistics

HERE = os.path.dirname(os.path.abspath(__file__))
RES = os.path.join(HERE, "results")
SRC = os.path.join(RES, "readout_wobble_pair_blocks_and_phase_tripling_20261214_per_step.tsv")
OUT = os.path.join(RES, "readout_wobble_c_by_phase_band_and_block_mirror_20261214")

TAU_LO, TAU_HI = 40, 340
BAND = 0.08          # x の帯の半幅
N_DEEP = 15

lines = []


def P(s=""):
    print(s)
    lines.append(s)


def circ(a, b):
    d = abs(a - b) % 1.0
    return min(d, 1.0 - d)


def stats(v):
    return {
        "count": len(v),
        "mean": statistics.mean(v),
        "median": statistics.median(v),
        "min": min(v),
        "max": max(v),
        "stdev": statistics.pstdev(v),
    }


def main():
    rows = []
    with open(SRC, encoding="utf-8") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            t = int(r["tau"])
            if TAU_LO <= t <= TAU_HI:
                rows.append({
                    "tau": t,
                    "c": float(r["c_C"]),
                    "x1": float(r["x_diff"]),
                    "x2": float(r["x_diff_m2"]),
                    "x3": float(r["x_diff_m3"]),
                })
    out = {"source": os.path.relpath(SRC, HERE), "tau_range": [TAU_LO, TAU_HI],
           "steps": len(rows), "band_half_width": BAND}

    P(f"入力: {os.path.relpath(SRC, HERE)}")
    P(f"対象: τ={TAU_LO}〜{TAU_HI} の {len(rows)} 歩")
    P()

    # (1) 3 つの大きい区画の x の関係
    P("(1) 3 つの大きい区画の位相差 x の関係（円周上の距離の最大値）")
    rel = {}
    for name, key in (("m=2", "x2"), ("m=3", "x3")):
        same = max(circ(r[key], r["x1"]) for r in rows)
        mirror = max(circ(r[key], 1.0 - r["x1"]) for r in rows)
        rel[name] = {"max_dist_to_x_m1": same, "max_dist_to_1_minus_x_m1": mirror}
        P(f"  {name}:  x(m=1) との距離の最大 {same:.3e}   1−x(m=1) との距離の最大 {mirror:.3e}")
    out["block_phase_relation"] = rel
    P()

    # (2) x の帯ごとの c
    P(f"(2) x の帯ごとの c（帯の半幅 {BAND}）")
    bands = {
        "x が 1/4 か 3/4 の近く": [r["c"] for r in rows
                               if min(circ(r["x1"], 0.25), circ(r["x1"], 0.75)) < BAND],
        "x が 0 か 1/2 の近く": [r["c"] for r in rows
                              if min(circ(r["x1"], 0.0), circ(r["x1"], 0.5)) < BAND],
    }
    bands["どちらでもない"] = [r["c"] for r in rows
                        if min(circ(r["x1"], 0.25), circ(r["x1"], 0.75)) >= BAND
                        and min(circ(r["x1"], 0.0), circ(r["x1"], 0.5)) >= BAND]
    out["c_by_band"] = {}
    for name, v in bands.items():
        s = stats(v)
        out["c_by_band"][name] = s
        P(f"  {name}: {s['count']} 歩  平均 {s['mean']:.4f}  中央値 {s['median']:.4f}  "
          f"最小 {s['min']:.4f}  最大 {s['max']:.4f}  標準偏差 {s['stdev']:.4f}")
    P()

    # (3) 深い順
    P(f"(3) c が深い順に {N_DEEP} 歩")
    P("  tau    c          x        0・1/2 までの距離   1/4・3/4 までの距離")
    deep = sorted(rows, key=lambda r: r["c"])[:N_DEEP]
    out["deepest"] = []
    for r in deep:
        d0 = min(circ(r["x1"], 0.0), circ(r["x1"], 0.5))
        dq = min(circ(r["x1"], 0.25), circ(r["x1"], 0.75))
        out["deepest"].append({"tau": r["tau"], "c": r["c"], "x": r["x1"],
                               "dist_to_0_or_half": d0, "dist_to_quarter": dq})
        P(f"  {r['tau']:4d}  {r['c']:9.4f}  {r['x1']:.4f}   {d0:.4f}               {dq:.4f}")
    P(f"  このうち 0・1/2 までの距離が {BAND} 未満: "
      f"{sum(1 for d in out['deepest'] if d['dist_to_0_or_half'] < BAND)} 歩、"
      f"最大の距離 {max(d['dist_to_0_or_half'] for d in out['deepest']):.4f}")

    with open(OUT + ".txt", "w", encoding="utf-8") as f:
        f.write("\n".join(lines) + "\n")
    with open(OUT + ".json", "w", encoding="utf-8") as f:
        json.dump(out, f, ensure_ascii=False, indent=1)


if __name__ == "__main__":
    main()
