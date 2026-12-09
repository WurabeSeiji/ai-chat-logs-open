#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""N = 512 の延長走行で、主成分を持つ 196 ブロックの型の内訳と重みの推移を読む（2026-12-09）。

主任（Web の Gemini 4 Neon）の指示「作業 (c-3)」による。新しい走行はしない。
入力: τ = 100,110,...,150 の状態（analyze_n512_c3window_resume_blocks_20261209.FILES と同じ）。
外側のマス・中間のマスの型: A0 = (0,0,0)、B1 = (0,m,m)、B2 = (m,0,m)、B3 = (m,m,0)、Phi = 残り。
ブロックの型 = (外側の型, 中間の型) の 25 通り。
読むもの（各 τ、型の組ごと）:
  n_blocks      : その型の組のブロックの総数（O8 の台の上）
  n_blocks_dom  : 主成分（最大の log2 から 20 以内）を持つブロックの個数
  weight        : 二乗和の割合（全成分。倍精度）
  log2_weight_per_block : weight / n_blocks の log2（1 ブロックあたり）
あわせて、「主の 14 ブロック」= (A0,B2) と (B2,A0) 以外の重みの合計 rest_weight を各 τ で出し、
10 歩ごとの比（rest_weight(τ+10)/rest_weight(τ)）を出す。
出力: runs/n512_c3window_uniform_defect_tau100_20261209/resume_100_150/blocktypes/
"""
from __future__ import annotations

import json
import math
import pathlib
import sys

sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import analyze_n512_c3window_resume_blocks_20261209 as ab  # noqa: E402

an = ab.an
OUT = an.RUN / "resume_100_150" / "blocktypes"
TYPES = ("A0", "B1", "B2", "B3", "Phi")


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    o8 = sorted(an.runb.anti.O8_DICT.keys())
    nblk = {(a, b): 0 for a in TYPES for b in TYPES}
    for c1 in o8:
        for c2 in o8:
            nblk[(ab.typ(c1), ab.typ(c2))] += 1
    f = open(OUT / "blocktypes.tsv", "w", encoding="utf-8", newline="\n")
    f.write("tau\touter_type\tmid_type\tn_blocks\tn_blocks_dom\tweight\tlog2_weight_per_block\n")
    rest = {}
    summary = {}
    for t, path in ab.FILES.items():
        v = an.read_log2(path)
        g = max(v.values())
        w = {k: 0.0 for k in nblk}
        dom = {k: set() for k in nblk}
        for (i, j, k), lg in v.items():
            de = lg - g
            ok, mk = (i // 64, j // 64, k // 64), ((i // 8) % 8, (j // 8) % 8, (k // 8) % 8)
            key = (ab.typ(ok), ab.typ(mk))
            if de >= -20:
                dom[key].add((ok, mk))
            if de > -400:
                w[key] += 2.0 ** (2 * de)
        tot = sum(w.values())
        rec = {}
        for key in nblk:
            fr = w[key] / tot
            lw = math.log2(fr / nblk[key]) if fr > 0 else float("-inf")
            rec[f"{key[0]}x{key[1]}"] = {"n_blocks": nblk[key], "n_blocks_dom": len(dom[key]), "weight": fr, "log2_weight_per_block": lw}
            f.write(f"{t}\t{key[0]}\t{key[1]}\t{nblk[key]}\t{len(dom[key])}\t{fr:.6e}\t{lw:.3f}\n")
        rest[t] = 1.0 - rec["A0xB2"]["weight"] - rec["B2xA0"]["weight"]
        summary[str(t)] = rec
        domtypes = {k: r["n_blocks_dom"] for k, r in rec.items() if r["n_blocks_dom"] > 0}
        print(f"tau={t} dom blocks by type: {domtypes} rest_weight={rest[t]:.6e}", flush=True)
    f.close()
    taus = sorted(rest)
    with open(OUT / "rest_weight.tsv", "w", encoding="utf-8", newline="\n") as f2:
        f2.write("tau\trest_weight\tratio_to_prev_10_steps\tper_step_factor\n")
        for n, t in enumerate(taus):
            if n == 0:
                f2.write(f"{t}\t{rest[t]:.6e}\t\t\n")
            else:
                r = rest[t] / rest[taus[n - 1]]
                f2.write(f"{t}\t{rest[t]:.6e}\t{r:.6f}\t{r ** 0.1:.6f}\n")
    (OUT / "summary.json").write_text(json.dumps({"script": pathlib.Path(__file__).name, "rest_weight": {str(k): x for k, x in rest.items()},
                                                  "per_tau": summary}, indent=1, ensure_ascii=False), encoding="utf-8")


if __name__ == "__main__":
    main()
