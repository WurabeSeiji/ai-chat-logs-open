#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""14 ブロック以外の重みの減り方が指数かべき乗かを、手元の 6 点で比べる（2026-12-09）。

主任（Web の Gemini 4 Neon）の指示「作業 (d-2)」による。新しい走行はしない。
入力: runs/n512_c3window_uniform_defect_tau100_20261209/resume_100_150/blocktypes/rest_weight.tsv（τ = 100,110,...,150）。
比べる式（y = 重み、log y への最小二乗）:
  指数      : log y = a − b·τ                    （未知数 2）
  べき乗    : log y = a − α·log(τ − τ0)          （未知数 3。τ0 を 0.0 から 99.5 まで 0.5 刻みで動かし、各 τ0 で a, α を最小二乗）
  定数＋べき: y = y∞ + c·(τ − τ0)^(−α) は 6 点で未知数 4 になり決められないので、行わない。
出すもの: 各式の残差の二乗平均平方根（log y の単位）、べき乗の最良の τ0 と α、
          残差が最良値の 2 倍以内に収まる τ0 と α の範囲（決まり具合の目安）。
6 点・3 未知数の当てはめなので、α の値は目安にしかならない。
出力: runs/n512_c3window_uniform_defect_tau100_20261209/resume_100_150/blocktypes/decay_law.json, decay_law.tsv
"""
from __future__ import annotations

import csv
import json
import pathlib

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
D = HERE / "runs" / "n512_c3window_uniform_defect_tau100_20261209" / "resume_100_150" / "blocktypes"


def main() -> None:
    rows = list(csv.DictReader(open(D / "rest_weight.tsv", encoding="utf-8"), delimiter="\t"))
    tau = np.array([float(r["tau"]) for r in rows])
    ly = np.log(np.array([float(r["rest_weight"]) for r in rows]))

    def fit(x):
        A = np.stack([np.ones_like(x), x], axis=1)
        coef, *_ = np.linalg.lstsq(A, ly, rcond=None)
        res = ly - A @ coef
        return coef, float(np.sqrt((res ** 2).mean())), res

    ce, rms_e, res_e = fit(tau)
    scan = []
    for t0 in np.arange(0.0, 99.75, 0.5):
        c, rms, res = fit(np.log(tau - t0))
        scan.append((float(t0), float(-c[1]), rms, res))
    best = min(scan, key=lambda s: s[2])
    ok = [s for s in scan if s[2] <= 2 * best[2]]
    out = {
        "script": pathlib.Path(__file__).name, "n_points": len(rows),
        "exponential": {"per_step_factor": float(np.exp(ce[1])), "rms_log": rms_e, "residuals": res_e.tolist()},
        "power": {"tau0_best": best[0], "alpha_best": best[1], "rms_log": best[2], "residuals": best[3].tolist(),
                  "tau0_range_within_2x_rms": [ok[0][0], ok[-1][0]], "alpha_range_within_2x_rms": [min(s[1] for s in ok), max(s[1] for s in ok)]},
    }
    (D / "decay_law.json").write_text(json.dumps(out, indent=1, ensure_ascii=False), encoding="utf-8")
    with open(D / "decay_law.tsv", "w", encoding="utf-8", newline="\n") as f:
        f.write("tau0\talpha\trms_log\n")
        for s in scan:
            f.write(f"{s[0]:.1f}\t{s[1]:.6f}\t{s[2]:.6e}\n")
    print(json.dumps({k: (v if k != "power" else {kk: vv for kk, vv in v.items() if kk != "residuals"}) for k, v in out.items()
                      if k != "exponential"} | {"exponential": {"per_step_factor": out["exponential"]["per_step_factor"], "rms_log": rms_e}},
                     ensure_ascii=False, indent=1))


if __name__ == "__main__":
    main()
