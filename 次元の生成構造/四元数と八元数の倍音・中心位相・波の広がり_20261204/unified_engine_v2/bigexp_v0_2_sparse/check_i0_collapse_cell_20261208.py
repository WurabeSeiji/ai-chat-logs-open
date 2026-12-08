#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""種なし（I0）の長期走行が 1 成分に崩れた後、どのマスが残っているか、2 番目に大きい成分との差、
I1 の長期走行の 1 色の状態でどの色が残っているかを、精度ごとに出す（2026-12-08）。
出力：runs/n64_spontaneous_long_20261208/collapse_cells.json
"""
import importlib.util
import json
import pathlib
from collections import Counter

HERE = pathlib.Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location("sb", HERE / "analyze_n64_symmetry_breaking_seeds_20261208.py")
sb = importlib.util.module_from_spec(spec); spec.loader.exec_module(sb)
RUN = HERE / "runs" / "n64_spontaneous_long_20261208"
out = {}
for cond, taus in (("I0", (1000, 2000, 5000)), ("I1", (500, 1000, 5000))):
    for prec in (256, 512):
        for tau in taus:
            v = sb.load(RUN / f"{cond}_p{prec}" / "states" / f"state_tau_{tau:06d}.tri2")
            ranked = sorted(v.items(), key=lambda kv: -kv[1][1])
            top = ranked[0][1][1]
            rec = {"top_cells": [[list(k), ("-" if n else "+"), round(lg - top, 2)] for k, (n, lg) in ranked[:4]],
                   "n_within_2^-60": sum(1 for _, (n, lg) in ranked if lg - top > -60)}
            if cond == "I1":
                big = [k for k, (n, lg) in ranked if lg - top > -60]
                rec["inner_pairs_of_big"] = dict(Counter(f"{(k[0]%8)//2}{(k[1]%8)//2}{(k[2]%8)//2}" for k in big))
            out[f"{cond}_p{prec}_tau{tau}"] = rec
            print(cond, prec, tau, rec, flush=True)
(RUN / "collapse_cells.json").write_text(json.dumps(out, indent=1), encoding="utf-8")
