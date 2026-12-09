#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""作業 (g) の乱れあり走行で、潰れていく過程と行き先の状態を読む（2026-12-09）。

入力: runs/n512_14block_perturbation_g_20261209/<case>/（per_step.tsv、10 歩ごとの状態）。
読むもの:
  (1) per_step.tsv の τ = 150〜170 の毎歩の外側・中間の参加率と 3 色の重み（collapse_steps.tsv にそのまま写す）。
  (2) τ = 160 と 250 の状態について、ブロックごとの重み（二乗和の割合、倍精度）の上位 20 と、
      いちばん重いブロックの中の内側のマスごとの重みの上位 16（最大成分の 2^-60 未満は 0 とみなす）。
  (3) τ = 250 のいちばん重いブロックの内側の 512 成分の向きと、(a) τ = 240 の同じブロックの向き、
      (b) 対照走行の τ = 250 の同じブロックの向き、との内積の絶対値。
出力: runs/n512_14block_perturbation_g_20261209/<case>/final_state/
"""
from __future__ import annotations

import argparse
import csv
import json
import pathlib
import sys

import numpy as np

sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import run_n512_14block_perturbation_g_20261209 as g  # noqa: E402


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--case", required=True)
    args = ap.parse_args()
    rd = g.BASE / args.case
    out = rd / "final_state"
    out.mkdir(parents=True, exist_ok=True)
    rows = list(csv.DictReader(open(rd / "per_step.tsv", encoding="utf-8"), delimiter="\t"))
    with open(out / "collapse_steps.tsv", "w", encoding="utf-8", newline="\n") as f:
        f.write("tau\tdom_nz\touter_pr\tmid_pr\tpair23\tpair45\tpair67\n")
        for r in rows:
            if int(r["tau"]) <= 170:
                f.write("\t".join(r[k] for k in ("tau", "dom_nz", "outer_pr", "mid_pr", "pair23", "pair45", "pair67")) + "\n")
                print(r["tau"], r["dom_nz"], r["outer_pr"], r["mid_pr"], r["pair23"], r["pair45"], r["pair67"], flush=True)
    summary = {"script": pathlib.Path(__file__).name, "case": args.case}
    blocks = [(a, b) for a in g.O8 for b in g.O8]
    vec = {}
    for t in (160, 240, 250):
        a = g.load(rd / "run_p512" / "states" / f"state_tau_{t:06d}.tri2")
        wb = (a ** 2).sum(axis=1)
        order = np.argsort(-wb)
        top = int(order[0])
        vec[t] = (top, a[top] / np.linalg.norm(a[top]))
        if t == 240:
            continue
        with open(out / f"top_blocks_tau{t}.tsv", "w", encoding="utf-8", newline="\n") as f:
            f.write("rank\touter\tmid\touter_type\tmid_type\tweight\n")
            for n in range(20):
                o, m = blocks[int(order[n])]
                f.write(f"{n + 1}\t{o}\t{m}\t{g.typ(o)}\t{g.typ(m)}\t{wb[order[n]]:.6e}\n")
        wi = a[top] ** 2 / (a[top] ** 2).sum()
        oi = np.argsort(-wi)[:16]
        with open(out / f"top_inner_cells_tau{t}.tsv", "w", encoding="utf-8", newline="\n") as f:
            f.write("rank\ta1\ta2\ta3\tfraction_in_block\tvalue_over_block_norm\n")
            for n, c in enumerate(oi):
                c = int(c)
                f.write(f"{n + 1}\t{c // 64}\t{(c // 8) % 8}\t{c % 8}\t{wi[c]:.6e}\t{a[top][c] / np.linalg.norm(a[top]):+.6f}\n")
        summary[f"tau{t}"] = {"top_block": [list(blocks[top][0]), list(blocks[top][1])], "top_block_weight": float(wb[top]),
                              "second_block_weight": float(wb[order[1]]), "n_blocks_weight_gt_1e-6": int((wb > 1e-6).sum()),
                              "top_inner_cells": [[int(c) // 64, (int(c) // 8) % 8, int(c) % 8, float(wi[int(c)])] for c in oi[:8]]}
        print(f"tau={t} top block {blocks[top]} weight {wb[top]:.6f} second {wb[order[1]]:.3e} cells", summary[f"tau{t}"]["top_inner_cells"], flush=True)
    c = g.load(g.CTRL_STATES / "state_tau_000250.tri2")
    top = vec[250][0]
    cc = c[top] / np.linalg.norm(c[top])
    summary["overlap_tau250_vs_tau240_same_block"] = float(abs(vec[250][1] @ vec[240][1])) if vec[240][0] == top else None
    summary["overlap_tau250_vs_control_tau250_same_block"] = float(abs(vec[250][1] @ cc))
    print("overlap 250 vs 240:", summary["overlap_tau250_vs_tau240_same_block"], " 250 vs control:", summary["overlap_tau250_vs_control_tau250_same_block"], flush=True)
    (out / "summary.json").write_text(json.dumps(summary, indent=1, ensure_ascii=False), encoding="utf-8")


if __name__ == "__main__":
    main()
