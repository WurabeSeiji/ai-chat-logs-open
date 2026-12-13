#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""軌跡の記録（trajectory.tsv）から、1 歩ごとの c(τ) = L(τ) − 3·L(τ−1) を出す（2026-12-14）。

L = log2(Σ x²)。エンジンは 1 歩ごとに E ← 3E + k_tri と更新し、norm_log2 = log2(√Σ(保存値)²) を記録する。
真の値は 保存値 × 2^E なので  L = 2(E + norm_log2)、したがって
  c(τ) = L(τ) − 3 L(τ−1) = 2 (k_tri(τ) + norm_log2(τ) − 3 norm_log2(τ−1))。
norm_log2 は倍精度の記録なので、c の精度は 12〜13 桁。走行はしない。

出力：results/readout_sum_of_squares_step_increment_from_trajectory_20261214_<run>.tsv
"""
import os
HERE = os.path.dirname(os.path.abspath(__file__))
R512 = "unified_engine_v2/bigexp_v0_3_sparse_fullsave/runs/n512_uniform_thin_seed_tau5000_20261212"
RUNS = {
    "N64": ["unified_engine_v2/bigexp_v0_1/runs/n64_bg_generation_states_to_tau5000_20261212/I1_prec512/trajectory.tsv"],
    "N512": [R512 + "/stage1_tau0_to_400/trajectory.tsv", R512 + "/stage2_tau400_to_5000/trajectory.tsv"],
}
for name, paths in RUNS.items():
    rows = {}
    for p in paths:
        with open(os.path.join(HERE, p)) as f:
            head = f.readline().rstrip("\n").split("\t")
            ik, inorm = head.index("k_tri"), head.index("norm_log2")
            for line in f:
                q = line.rstrip("\n").split("\t")
                if len(q) < len(head):
                    continue            # 書きかけの行
                rows.setdefault(int(q[0]), (int(q[ik]), float(q[inorm])))
    out = os.path.join(HERE, "results", f"readout_sum_of_squares_step_increment_from_trajectory_20261214_{name}.tsv")
    taus = sorted(rows)
    with open(out, "w") as f:
        f.write("tau\tk_tri\tnorm_log2\tc\n")
        for t in taus:
            if t - 1 in rows:
                k, n = rows[t]
                f.write(f"{t}\t{k}\t{n!r}\t{2 * (k + n - 3 * rows[t - 1][1]):.12f}\n")
    print(name, "τ =", taus[0], "〜", taus[-1], "→", os.path.relpath(out, HERE))
