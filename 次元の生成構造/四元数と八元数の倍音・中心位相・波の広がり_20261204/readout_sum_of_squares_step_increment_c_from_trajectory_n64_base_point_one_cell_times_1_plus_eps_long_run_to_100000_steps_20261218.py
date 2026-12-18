#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""軌跡の記録（trajectory.tsv）から、1 歩ごとの c(τ) = L(τ) − 3·L(τ−1) を出す：N = 64 の基点で 1 マスを (1+ε) 倍にした 10 万歩の走行 3 本。2026-12-18

式は 12/14 の読出し（readout_sum_of_squares_step_increment_from_trajectory_20261214.py）と同じ:
  L = log2(Σ x²)。エンジンは 1 歩ごとに E ← 3E + k_tri と更新し、norm_log2 = log2(√Σ(保存値)²) を記録する。
  c(τ) = L(τ) − 3 L(τ−1) = 2 (k_tri(τ) + norm_log2(τ) − 3 norm_log2(τ−1))。
norm_log2 は倍精度の記録なので、c の精度は 12〜13 桁。走行はしない。trajectory.tsv は全ての歩（1〜100,000）を持つ。
出力：results/<このファイル名>_<eps>.tsv（tau、k_tri、norm_log2、c）
使い方: python3 このファイル
"""
import os

HERE = os.path.dirname(os.path.abspath(__file__))
RUN = ("unified_engine_v2/bigexp_v0_4_sparse_seed_every_step/runs/"
       "n64_base_point_state_with_one_cell_times_1_plus_eps_in_one_block_long_run_to_100000_steps_20261218")
STEM = os.path.splitext(os.path.basename(__file__))[0]
for eps in ("1over16", "1over1024", "1over640000"):
    rows = {}
    with open(os.path.join(HERE, RUN, f"block_000_one_cell_606_times_1_plus_{eps}", "trajectory.tsv")) as f:
        head = f.readline().rstrip("\n").split("\t")
        ik, inorm = head.index("k_tri"), head.index("norm_log2")
        for line in f:
            q = line.rstrip("\n").split("\t")
            if len(q) < len(head):
                continue
            rows.setdefault(int(q[0]), (int(q[ik]), float(q[inorm])))
    out = os.path.join(HERE, "results", f"{STEM}_{eps}.tsv")
    taus = sorted(rows)
    with open(out, "w") as f:
        f.write("tau\tk_tri\tnorm_log2\tc\n")
        for t in taus:
            if t - 1 in rows:
                k, n = rows[t]
                f.write(f"{t}\t{k}\t{n!r}\t{2 * (k + n - 3 * rows[t - 1][1]):.12f}\n")
    print(eps, "τ =", taus[0], "〜", taus[-1], "→", os.path.relpath(out, HERE))
