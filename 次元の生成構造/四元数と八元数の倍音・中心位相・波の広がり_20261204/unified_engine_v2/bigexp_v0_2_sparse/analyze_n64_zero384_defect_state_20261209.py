#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""作業 (f-1) の N = 64 走行（ゼロの 384 マスに欠陥）で、状態が何になったかを読む（2026-12-09）。

入力: runs/n64_c3window_uniform_defect_zero384cell_tau300_p1024_20261209/run_p1024/states/ の 10 歩ごとの状態、
      比較として runs/n64_c3window_uniform_defect_tau300_p1024_20261209/run_p1024/states/（欠陥 (0,1,0)、作業 (e-2)）。
内側の区分（dom48, pureC8, other72, zero384）は (e-2) と同じ（参照 N = 8・1024 bit・τ = 100）。
各 τ について（|T| の log2 は倍精度。二乗和は最大成分を 1 として倍精度で計算）:
  w_dom48, w_pureC8, w_other72, w_zero384 : 内側の区分ごとの二乗和の割合
  n_dom_<区分>                            : 主成分（最大から 2^-20 以内）の個数
  n_dom_inner_cells                       : 主成分が乗る内側のマス (a1,a2,a3) の種類の数
  dom_per_block_min, dom_per_block_max    : 外側ブロックごとの主成分の個数の最小・最大
  outer_pr                                : 外側のマスごとの二乗和の参加率
  outer_w_spread                          : 外側ブロックごとの二乗和の log2(最大/最小)
  block0_w_vs_median                      : 欠陥ブロック (0,0,0) の二乗和と中央値の log2 の差
  inner_pr                                : 内側のマスごとの二乗和（全ブロックの和）の参加率
  pairXY                                  : 内側の添字 3 つがすべて {X,Y} に入る成分の二乗和の割合（(0,1),(2,3),(4,5),(6,7)）
  mixed                                   : どの組にも入らない成分の二乗和の割合
τ = 300 については、内側のマスごとの重み（上位 40）を top_inner_cells_tau300.tsv に書く。
出力: runs/n64_c3window_uniform_defect_zero384cell_tau300_p1024_20261209/state_analysis/
"""
from __future__ import annotations

import json
import pathlib
import sys

import numpy as np

sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import run_n64_c3window_uniform_defect_tau300_p1024_20261209 as e2  # noqa: E402

nu, anti = e2.nu, e2.anti
RUNS = {"zero384cell_3_5_2": HERE / "runs" / "n64_c3window_uniform_defect_zero384cell_tau300_p1024_20261209",
        "cell_0_1_0": HERE / "runs" / "n64_c3window_uniform_defect_tau300_p1024_20261209"}
OUT = RUNS["zero384cell_3_5_2"] / "state_analysis"
TAUS = list(range(0, 301, 10))
DOM = -20
CLASSES = ["dom48", "pureC8", "other72", "zero384"]
PAIRS = [(0, 1), (2, 3), (4, 5), (6, 7)]


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    r100 = nu.read_log2(e2.REF / "state_tau_000100.tri2")
    m100 = max(r100.values())
    cls = {}
    for k, v in r100.items():
        cls[k] = "dom48" if v - m100 >= DOM else ("pureC8" if max(k) < 2 else "other72")
    o8 = sorted(anti.O8_DICT.keys())
    oidx = {k: n for n, k in enumerate(o8)}
    cols = (["run", "tau", "nz"] + ["w_" + c for c in CLASSES] + ["n_dom_" + c for c in CLASSES] +
            ["n_dom_inner_cells", "dom_per_block_min", "dom_per_block_max", "outer_pr", "outer_w_spread",
             "block0_w_vs_median", "inner_pr"] + [f"pair{a}{b}" for a, b in PAIRS] + ["mixed"])
    summary = {"script": pathlib.Path(__file__).name, "runs": {k: str(v.relative_to(HERE)) for k, v in RUNS.items()}, "rows": {}}
    with open(OUT / "per_tau.tsv", "w", encoding="utf-8", newline="\n") as f:
        f.write("\t".join(cols) + "\n")
        for name, rd in RUNS.items():
            for t in TAUS:
                v = nu.read_log2(rd / "run_p1024" / "states" / f"state_tau_{t:06d}.tri2")
                gmax = max(v.values())
                wc = dict.fromkeys(CLASSES, 0.0)
                nd = dict.fromkeys(CLASSES, 0)
                w_out = np.zeros(64)
                nd_out = np.zeros(64, dtype=int)
                w_in = np.zeros((8, 8, 8))
                dom_inner = set()
                wp = [0.0] * 4
                for (i, j, k), lg in v.items():
                    ik = (i % 8, j % 8, k % 8)
                    c = cls.get(ik, "zero384")
                    de = lg - gmax
                    if de >= DOM:
                        nd[c] += 1
                        nd_out[oidx[(i // 8, j // 8, k // 8)]] += 1
                        dom_inner.add(ik)
                    if de > -400:
                        w = 2.0 ** (2 * de)
                        wc[c] += w
                        w_out[oidx[(i // 8, j // 8, k // 8)]] += w
                        w_in[ik] += w
                        for n, (a, b) in enumerate(PAIRS):
                            if all(x in (a, b) for x in ik):
                                wp[n] += w
                tot = w_out.sum()
                po = w_out / tot
                pi = (w_in / tot).ravel()
                row = {"run": name, "tau": t, "nz": len(v), "n_dom_inner_cells": len(dom_inner),
                       "dom_per_block_min": int(nd_out.min()), "dom_per_block_max": int(nd_out.max()),
                       "outer_pr": float(1 / (po ** 2).sum()), "outer_w_spread": float(np.log2(w_out.max() / w_out.min())),
                       "block0_w_vs_median": float(np.log2(w_out[oidx[(0, 0, 0)]] / np.median(w_out))),
                       "inner_pr": float(1 / (pi ** 2).sum()), "mixed": 1 - sum(wp) / tot}
                for c in CLASSES:
                    row["w_" + c] = wc[c] / tot
                    row["n_dom_" + c] = nd[c]
                for n, (a, b) in enumerate(PAIRS):
                    row[f"pair{a}{b}"] = wp[n] / tot
                f.write("\t".join(f"{row[c]:.8g}" if isinstance(row[c], float) else str(row[c]) for c in cols) + "\n")
                summary["rows"][f"{name}/{t}"] = row
                if t == 300:
                    with open(OUT / f"top_inner_cells_tau300_{name}.tsv", "w", encoding="utf-8", newline="\n") as g:
                        g.write("rank\ta1\ta2\ta3\tclass\tfraction\n")
                        order = np.argsort(-pi)[:40]
                        for r, n in enumerate(order):
                            ik = (int(n) // 64, (int(n) // 8) % 8, int(n) % 8)
                            g.write(f"{r + 1}\t{ik[0]}\t{ik[1]}\t{ik[2]}\t{cls.get(ik, 'zero384')}\t{pi[n]:.6e}\n")
                if t % 50 == 0:
                    print(name, t, {c: (round(row[c], 5) if isinstance(row[c], float) else row[c]) for c in cols[2:]}, flush=True)
    (OUT / "summary.json").write_text(json.dumps(summary, indent=1, ensure_ascii=False), encoding="utf-8")


if __name__ == "__main__":
    main()
