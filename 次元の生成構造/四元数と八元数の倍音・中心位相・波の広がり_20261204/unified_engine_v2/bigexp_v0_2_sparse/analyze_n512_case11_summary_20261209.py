#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""11 件目（4 枚のスライスで比を変えた波、512 bit、τ = 200）の per_step.tsv から、md に書く要約の数値を出す（2026-12-09）。走行はしない。
出力: runs/n512_O8xG8xG8_h4_slices_asymmetric_wave_case11_20261209/summary_extremes.json
"""
import csv
import json
import math
import pathlib

import numpy as np

D = pathlib.Path(__file__).resolve().parent / "runs" / "n512_O8xG8xG8_h4_slices_asymmetric_wave_case11_20261209"
rows = list(csv.DictReader(open(D / "per_step.tsv", encoding="utf-8"), delimiter="\t"))
T = [int(r["tau"]) for r in rows]
col = lambda c: np.array([float(r[c]) for r in rows])


def ext(c, lo, hi=200):
    sel = [(float(r[c]), int(r["tau"])) for r in rows if lo <= int(r["tau"]) <= hi and not math.isnan(float(r[c]))]
    return {"min": min(sel), "max": max(sel)}


def fit(y, lo, hi):
    x = np.arange(lo, hi + 1, dtype=float)
    yy = y[lo:hi + 1]
    a, b = np.polyfit(x, yy, 1)
    return {"tau": [lo, hi], "slope_per_step": float(a), "intercept": float(b), "rms_residual": float(np.sqrt(np.mean((yy - a * x - b) ** 2)))}


out = {"n_steps": len(rows),
       "nz_values": sorted({int(r["nz"]) for r in rows}), "dom_nz_values": sorted({int(r["dom_nz"]) for r in rows}),
       "n_wave_cells_values": sorted({int(float(r["n_wave_cells"])) for r in rows}),
       "bg_pr_outer": ext("bg_pr_outer", 0), "bg_pr_outer_lowest5": sorted((float(r["bg_pr_outer"]), int(r["tau"])) for r in rows)[:5],
       "w_other_max": float(col("w_other").max()), "bg_off_o8_blocks_max": float(col("bg_off_o8_blocks").max()),
       "wv_B4to7_max": float(max(col(f"wv_B{B}").max() for B in range(4, 8))),
       "log2_dB_bg_tau1_200": ext("log2_dB_bg", 1), "log2_dB_bg_tau10_200": ext("log2_dB_bg", 10),
       "log2_dB_bg_fit_10_200": {**fit(col("log2_dB_bg"), 10, 200)},
       "log2_dB_bg_top5": sorted(((float(r["log2_dB_bg"]), int(r["tau"])) for r in rows[1:]), reverse=True)[:5],
       "log2_dB_bg_n_over": {str(th): int(sum(1 for r in rows[1:] if float(r["log2_dB_bg"]) > th)) for th in (-9.0, -8.5, -8.0)},
       "wave_amp_tau0": float(rows[0]["wave_amp"]), "log2_wave_amp_tau0": float(rows[0]["log2_wave_amp"]),
       "log2_wave_amp_tau2_200": ext("log2_wave_amp", 2), "wave_amp_tau2_200": ext("wave_amp", 2),
       "log2_wave_amp_tau2_140": ext("log2_wave_amp", 2, 140), "log2_wave_amp_tau141_200": ext("log2_wave_amp", 141),
       "log2_wave_amp_fit_10_200": fit(col("log2_wave_amp"), 10, 200),
       "wv_pr_outer": {str(t): float(rows[t]["wv_pr_outer"]) for t in (0, 1, 2, 5, 10, 50, 100, 150, 200)}, "wv_pr_outer_tau5_200": ext("wv_pr_outer", 5),
       "wv_pr_mid_tau1_200": ext("wv_pr_mid", 1)}
# スライスの重み
w = {B: col(f"wv_B{B}") for B in range(4)}
out["slice_weights"] = {
    "at": {str(t): [float(w[B][t]) for B in range(4)] for t in (0, 1, 2, 5, 10, 25, 50, 75, 100, 125, 150, 175, 200)},
    "max_abs_B0_minus_B1": float(np.max(np.abs(w[0] - w[1]))), "max_abs_B2_minus_B3": float(np.max(np.abs(w[2] - w[3]))),
    "B0": ext("wv_B0", 0), "B2": ext("wv_B2", 0),
    "B0_fit_10_200": fit(w[0], 10, 200), "B0_fit_10_100": fit(w[0], 10, 100), "B0_fit_100_200": fit(w[0], 100, 200),
    "B0_one_step_change": {"min": float(np.min(np.diff(w[0]))), "max": float(np.max(np.diff(w[0]))), "n_up": int(np.sum(np.diff(w[0]) > 0)), "n_down": int(np.sum(np.diff(w[0]) < 0))},
    "B0_plus_B2_minus_half_max_abs": float(np.max(np.abs(w[0] + w[2] - 0.5))),
}
# 相対の角度と比
out["relative_phase"] = {f"dth_{B}": {"max_abs_dev_from_" + ("pi" if B in (1, 3) else "0"):
                                      float(np.max(np.abs(np.abs(col(f"dth_{B}")) - (math.pi if B in (1, 3) else 0.0))))} for B in (1, 2, 3)}
out["qabs_ratio"] = {f"qratio_{B}": {**ext(f"qratio_{B}", 0), "at": {str(t): float(rows[t][f"qratio_{B}"]) for t in (0, 50, 100, 150, 200)}} for B in (1, 2, 3)}
out["raw_q_sign_alternation"] = {
    "even_steps_q1_equals_minus_q0": int(sum(1 for r in rows if int(r["tau"]) % 2 == 0 and float(r["qre_1"]) == -float(r["qre_0"]) and float(r["qim_1"]) == -float(r["qim_0"]))),
    "odd_steps_q1_equals_plus_q0": int(sum(1 for r in rows if int(r["tau"]) % 2 == 1 and float(r["qre_1"]) == float(r["qre_0"]) and float(r["qim_1"]) == float(r["qim_0"]))),
    "max_rel_dev_qs1_plus_qs0": float(np.max(np.hypot(col("qsre_1") + col("qsre_0"), col("qsim_1") + col("qsim_0")) / np.maximum(col("qabs_0"), 1e-300))),
    "max_rel_dev_qs3_plus_qs2": float(np.max(np.hypot(col("qsre_3") + col("qsre_2"), col("qsim_3") + col("qsim_2")) / np.maximum(col("qabs_2"), 1e-300)))}
out["qabs_0"] = ext("qabs_0", 1)
out["cov"] = {f"cov_{B}": ext(f"cov_{B}", 1) for B in (0, 2)}
(D / "summary_extremes.json").write_text(json.dumps(out, indent=1, ensure_ascii=False), encoding="utf-8")
print(json.dumps(out, ensure_ascii=False))
