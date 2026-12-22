#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""readout_none_against_triangle.tsv から、37 本の表（Markdown）を作る。数の手打ちなし。止まったかどうかの決め方は作図のプログラムと同じ。2026-12-22
出力: runs/past_37_runs_triangle_20261222/table_37_runs.md
"""
import csv, pathlib
O = pathlib.Path(__file__).resolve().parent / "runs" / "past_37_runs_triangle_20261222"; g = lambda v: v != "-" and float(v) < 1e-6; n = {"none": 0, "triangle": 0}; r1 = 0
out = ["| 走行 | N | 精度 | 歩数 | なし：特異値の数 | なし：マス | なし | 三角形ごと：特異値の数 | 三角形ごと：マス | 三角形ごと |", "|---|---|---|---|---|---|---|---|---|---|"]
for r in csv.DictReader(open(O / "readout_none_against_triangle.tsv", encoding="utf-8"), delimiter="\t"):
    a, b = g(r["none_half"]), g(r["triangle_step2"]); n["none"] += a; n["triangle"] += b; r1 += b and r["triangle_parts"] == "1,1,1"
    w = "変化中" if not b else ("静止" if g(r["triangle_step1"]) else "周期 2")
    out.append(f"| {r['run']} | {r['N']} | {r['prec']} | {int(r['none_tau']):,} | {r['none_parts']} | {int(r['none_cells64']):,} | {'止まった' if a else '変化中'} | {r['triangle_parts']} | {int(r['triangle_cells64']):,} | {w} |")
out.append(f"\n止まった本数：正規化なし {n['none']}、三角形ごと {n['triangle']}（うち 1,1,1 は {r1}）")
(O / "table_37_runs.md").write_text("\n".join(out) + "\n", encoding="utf-8"); print("\n".join(out))
