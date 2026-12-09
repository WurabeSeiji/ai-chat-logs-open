#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""N = 8 の ℂ³ 最終状態が周期 1 か 2 かの確認（2026-12-09）。

主任（Web の Gemini 4 Neon）の指示「作業 (c-1)」の最初の確認（「まず周期 1 か 2 かを確認し…」）。
  - N = 8、O8 + ε_unif·E(0,1,0)（作業 (b) と同じ ε_unif、欠陥なし）、256 bit、τ = 120 まで毎歩保存。
  - 各 τ の状態 F_τ を倍精度に読み、最大成分の絶対値が 1 になるよう定数倍して比べる
    （この定数倍は比較のための読み方で、走行そのものには何も足していない）。
  - 調べる量（τ = 40..120）:
      (1) dist_p(τ) = min( max|F_{τ+p} − F_τ| , max|F_{τ+p} + F_τ| )、p = 1..24。
          周期 p（符号反転を含む）なら dist_p は 0 になる。
      (2) Tri(F_τ) を numpy で直接計算して定数倍したものと F_{τ+1} の差（エンジンの 1 歩が Tri であることの確認）。
      (3) 2 成分の組 z1 = (F[2,1,2], F[2,1,3])、z0 = (F[2,0,2], F[2,0,3]) の偏角（度）と、
          1 歩ごとの偏角の変化、|z0|/|z1|、小さい 24 マスの大きさ |F[2,4,6]|。
  - 主成分は 10^-6 より大きいマス。

出力: runs/n8_c3_final_state_periodicity_20261209/
"""
from __future__ import annotations

import json
import math
import pathlib
import subprocess
import sys

import mpmath
import numpy as np

sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parent / "bigexp_v0_1"))
import tri_bigexp_io as tbio  # noqa: E402
import run_n512_c3window_uniform_defect_tau100_20261209 as runb  # noqa: E402

ENGINE = HERE / "tri_bigexp_sparse_engine"
OUT = HERE / "runs" / "n8_c3_final_state_periodicity_20261209"
STEPS = 120
T0 = 40
PMAX = 24


def load(path: pathlib.Path) -> np.ndarray:
    rows = []
    with open(path, "r", encoding="utf-8") as f:
        in_body = False
        for line in f:
            if not in_body:
                if line.startswith("FORMAT"):
                    in_body = True
                continue
            p = line.split()
            if len(p) < 5 or p[3] == "0":
                continue
            rows.append((int(p[0]), int(p[1]), int(p[2]), tbio.hex_mant_to_mpf(p[3]), int(p[4])))
    em = max(r[4] for r in rows)
    A = np.zeros((8, 8, 8))
    for i, j, k, m, e in rows:
        A[i, j, k] = float(mpmath.ldexp(m, e - em))
    return A / np.abs(A).max()


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    eps = runb.eps_unif_string()
    rd = OUT / "n8_run"
    if not (rd / "states" / f"state_tau_{STEPS:06d}.tri2").exists():
        rd.mkdir(parents=True, exist_ok=True)
        cmd = [str(ENGINE), "--init", "O8", "--seed", f"0,1,0,{eps}", "--prec", "256", "--steps", str(STEPS),
               "--threads", "1", "--save-every", "1", "--out-dir", str(rd)]
        (rd / "run_args.json").write_text(json.dumps(cmd, indent=1, ensure_ascii=False), encoding="utf-8")
        subprocess.run(cmd, stdout=open(rd / "stdout.txt", "w"), stderr=open(rd / "stderr.txt", "w"), check=True)
    F = {t: load(rd / "states" / f"state_tau_{t:06d}.tri2") for t in range(T0, STEPS + 1)}

    def ang(x, y):
        return math.degrees(math.atan2(y, x))

    with open(OUT / "per_step.tsv", "w", encoding="utf-8", newline="\n") as f:
        f.write("tau\tn_cells_gt_1e-6\ttri_vs_next_maxdiff\targ_z1_deg\targ_z0_deg\tdarg_z1_deg\tdarg_z0_deg\tabs_z0_over_z1\tabs_small_cell\tdist_p1\tdist_p2\n")
        prev = None
        for t in range(T0, STEPS + 1):
            a = F[t]
            n = int((np.abs(a) > 1e-6).sum())
            if t + 1 in F:
                T = np.einsum("ipq,qjr,rpk->ijk", a, a, a)
                T = T / np.abs(T).max()
                tv = min(np.abs(T - F[t + 1]).max(), np.abs(T + F[t + 1]).max())
            else:
                tv = float("nan")
            a1, a0 = ang(a[2, 1, 2], a[2, 1, 3]), ang(a[2, 0, 2], a[2, 0, 3])
            r = math.hypot(a[2, 0, 2], a[2, 0, 3]) / math.hypot(a[2, 1, 2], a[2, 1, 3])

            def d(p):
                if t + p not in F:
                    return float("nan")
                return min(np.abs(F[t + p] - a).max(), np.abs(F[t + p] + a).max())

            if prev is None:
                d1 = d0 = float("nan")
            else:
                d1 = (a1 - prev[0] + 180) % 360 - 180
                d0 = (a0 - prev[1] + 180) % 360 - 180
            prev = (a1, a0)
            f.write(f"{t}\t{n}\t{tv:.3e}\t{a1:.6f}\t{a0:.6f}\t{d1:.6f}\t{d0:.6f}\t{r:.9f}\t{abs(a[2, 4, 6]):.9f}\t{d(1):.6f}\t{d(2):.6f}\n")

    with open(OUT / "dist_by_period.tsv", "w", encoding="utf-8", newline="\n") as f:
        f.write("p\tmin_dist_over_tau\tmax_dist_over_tau\ttau_range\n")
        best = {}
        for p in range(1, PMAX + 1):
            ds = [min(np.abs(F[t + p] - F[t]).max(), np.abs(F[t + p] + F[t]).max()) for t in range(60, STEPS - p + 1)]
            best[p] = (min(ds), max(ds))
            f.write(f"{p}\t{min(ds):.6f}\t{max(ds):.6f}\t60..{STEPS - p}\n")
    summary = {"script": pathlib.Path(__file__).name, "eps_unif_str": eps, "steps": STEPS,
               "dist_by_period": {str(p): v for p, v in best.items()},
               "smallest_max_dist": min(v[1] for v in best.values())}
    (OUT / "summary.json").write_text(json.dumps(summary, indent=1, ensure_ascii=False), encoding="utf-8")
    print("p : min..max dist (tau>=60)")
    for p, v in best.items():
        print(p, f"{v[0]:.4f}..{v[1]:.4f}")


if __name__ == "__main__":
    main()
