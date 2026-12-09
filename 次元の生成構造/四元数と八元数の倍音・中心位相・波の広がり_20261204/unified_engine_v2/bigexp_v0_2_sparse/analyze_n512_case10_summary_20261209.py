#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""10 件目（9 件目の初期値で τ = 400、512 bit と 1024 bit）の per_step.tsv から、md に書く要約の数値を出す（2026-12-09）。走行はしない。
  - 各精度の最大・最小、直線の当てはめ（最小二乗、τ = 10〜400。512 bit は τ = 10〜300 も）
  - 精度の差: 1 歩の比の当てはめ（τ = 10〜300）、最外に一様な部分とそれ以外、差が 2^-40・2^-20・2^-10・2^-3 を超える最初の歩
  - 512 bit と 1024 bit の読出しの一致: |d_log2_wave_amp|・|d_log2_dB_bg| が 1e-6 を超える最初の歩
  - 512 bit の τ ≥ 320 の状態: 読出しの列が前の歩と同じ（表の桁まで）になる最初の歩と、周期 1・2 の確認
  - 波の振幅の振れ（1024 bit の log2_wave_amp、τ = 13〜400）: 平均を引いた自己相関（ずれ 1〜150）と FFT の上位
出力: runs/n512_O8xG8xG8_h4_slices_wave_tau400_p512_p1024_case10_20261209/summary_extremes.json, wave_amp_autocorr.tsv, wave_amp_fft.tsv
"""
import csv
import json
import math
import pathlib

import numpy as np

D = pathlib.Path(__file__).resolve().parent / "runs" / "n512_O8xG8xG8_h4_slices_wave_tau400_p512_p1024_case10_20261209"
rows = list(csv.DictReader(open(D / "per_step.tsv", encoding="utf-8"), delimiter="\t"))
T = [int(r["tau"]) for r in rows]
col = lambda c: np.array([float(r[c]) for r in rows])


def ext(c, lo, hi=400):
    sel = [(float(r[c]), int(r["tau"])) for r in rows if lo <= int(r["tau"]) <= hi and not math.isnan(float(r[c]))]
    return {"min": min(sel), "max": max(sel)}


def fit(c, lo, hi):
    x = np.array([t for t in T if lo <= t <= hi], float)
    y = np.array([float(rows[t][c]) for t in T if lo <= t <= hi])
    a, b = np.polyfit(x, y, 1)
    return {"tau": [lo, hi], "bits_per_step": float(a), "factor_per_step": float(2 ** a), "rms_residual_bits": float(np.sqrt(np.mean((y - a * x - b) ** 2)))}


def first_over(c, thr, absval=False, lo=1):
    for r in rows:
        v = float(r[c])
        if int(r["tau"]) >= lo and not math.isnan(v) and (abs(v) if absval else v) > thr:
            return int(r["tau"])
    return None


out = {"n_steps": len(rows)}
for p in (512, 1024):
    P = f"p{p}_"
    out[P[:-1]] = {
        "nz_values": sorted({int(r[P + "nz"]) for r in rows}), "dom_nz_values": sorted({int(r[P + "dom_nz"]) for r in rows}),
        "n_wave_cells_values": sorted({int(float(r[P + "n_wave_cells"])) for r in rows}),
        "bg_pr_outer": ext(P + "bg_pr_outer", 0), "w_other_max": float(col(P + "w_other").max()), "bg_off_o8_blocks_max": float(col(P + "bg_off_o8_blocks").max()),
        "wv_B4to7_max": float(col(P + "wv_B4to7").max()),
        "log2_dB_bg_tau1_400": ext(P + "log2_dB_bg", 1), "log2_dB_bg_tau10_400": ext(P + "log2_dB_bg", 10), "log2_dB_bg_fit_10_400": fit(P + "log2_dB_bg", 10, 400),
        "log2_dB_bg_fit_10_300": fit(P + "log2_dB_bg", 10, 300),
        "log2_wave_amp_tau2_400": ext(P + "log2_wave_amp", 2), "wave_amp_tau2_400": ext(P + "wave_amp", 2), "log2_wave_amp_fit_10_400": fit(P + "log2_wave_amp", 10, 400),
        "log2_wave_amp_fit_10_300": fit(P + "log2_wave_amp", 10, 300),
        "wv_pr_outer_tau5_400": ext(P + "wv_pr_outer", 5), "wv_pr_mid_tau1_400": ext(P + "wv_pr_mid", 1), "bg_pr_mid": ext(P + "bg_pr_mid", 0),
        "qabs_0_tau1_400": ext(P + "qabs_0", 1), "cov_0_tau1_400": ext(P + "cov_0", 1),
    }
out["precision_diff"] = {
    "log2_diff_tau0": float(rows[0]["log2_diff"]), "log2_diff_tau300": float(rows[300]["log2_diff"]),
    "fit_10_300": fit("log2_diff", 10, 300), "fit_uniform_10_300": fit("log2_diff_uniform", 10, 300), "fit_nonuniform_10_300": fit("log2_diff_nonuniform", 10, 300),
    "nonuniform_minus_uniform_tau10_300": {"min": float(np.min((col("log2_diff_nonuniform") - col("log2_diff_uniform"))[10:301])),
                                           "max": float(np.max((col("log2_diff_nonuniform") - col("log2_diff_uniform"))[10:301]))},
    "wave_ch_minus_total_tau10_300": {"min": float(np.min((col("log2_diff_wave_ch") - col("log2_diff"))[10:301])),
                                      "max": float(np.max((col("log2_diff_wave_ch") - col("log2_diff"))[10:301]))},
    "first_tau_log2_diff_over": {str(th): first_over("log2_diff", th) for th in (-40, -20, -10, -3, -1)},
    "log2_diff_max": ext("log2_diff", 0), "log2_diff_tau330_400": ext("log2_diff", 330),
    "log2_diff_uniform_tau330_400": ext("log2_diff_uniform", 330), "log2_diff_nonuniform_tau330_400": ext("log2_diff_nonuniform", 330),
    "first_tau_abs_d_log2_wave_amp_over": {str(th): first_over("d_log2_wave_amp", th, True) for th in (1e-8, 1e-6, 1e-3, 1e-1)},
    "first_tau_abs_d_log2_dB_bg_over": {str(th): first_over("d_log2_dB_bg", th, True) for th in (1e-8, 1e-6, 1e-3, 1e-1)},
    "max_abs_d_log2_wave_amp_tau13_300": float(np.nanmax(np.abs(col("d_log2_wave_amp")[13:301]))),
    "max_abs_d_log2_dB_bg_tau13_300": float(np.nanmax(np.abs(col("d_log2_dB_bg")[13:301]))),
    "log2_dw_wave_tau13_300": ext("log2_dw_wave", 13, 300),
}
# 512 bit の τ ≥ 320: 読出しの列が前の歩・2 歩前と同じか
P = "p512_"
names = [P + c for c in ("log2_dB_bg", "log2_wave_amp", "bg_pr_outer", "bg_pr_mid", "wv_pr_mid", "qre_0", "qim_0")]
same1 = [t for t in T if t >= 1 and all(rows[t][c] == rows[t - 1][c] for c in names)]
same2 = [t for t in T if t >= 2 and all(rows[t][c] == rows[t - 2][c] for c in names)]
out["p512_after_wall"] = {"columns_compared": names, "first_tau_equal_to_previous_step": same1[0] if same1 else None, "n_steps_equal_to_previous": len(same1),
                          "equal_to_previous_through_400": bool(same1) and same1 == list(range(same1[0], 401)),
                          "first_tau_equal_to_two_steps_before": same2[0] if same2 else None,
                          "equal_to_two_before_through_400": bool(same2) and same2 == list(range(same2[0], 401)),
                          "values_at_400": {c: rows[400][c] for c in names + [P + "wave_amp", P + "w_wave", P + "wv_pr_outer", P + "nz"]}}
# 512 bit の τ ≥ 330: 読出しの列が P 歩前と同じ（表の桁まで）になる最小の P
per = {}
for Pd in range(1, 101):
    ts = [t for t in T if t - Pd >= 0 and all(rows[t][c] == rows[t - Pd][c] for c in names)]
    if ts and ts == list(range(ts[0], 401)):
        per = {"period_steps": Pd, "holds_from_tau": ts[0], "first_tau_of_cycle": ts[0] - Pd}
        break
out["p512_after_wall"]["smallest_period_to_100"] = per
if per:
    c0 = per["first_tau_of_cycle"]
    out["p512_after_wall"]["cycle_values"] = [{"tau": t, **{c: rows[t][c] for c in (P + "log2_wave_amp", P + "log2_dB_bg", P + "bg_pr_outer")}} for t in range(c0, c0 + per["period_steps"])]
# 512 bit の τ ≥ 326: 読出しが 1 歩でどれだけ変わるか（止まっていくかどうか）
def step_change(c, lo, hi):
    return float(max(abs(float(rows[t][c]) - float(rows[t - 1][c])) for t in range(lo, hi + 1)))
out["p512_after_wall"]["max_abs_one_step_change"] = {c: {f"{lo}-{hi}": step_change(c, lo, hi) for lo, hi in ((13, 320), (326, 330), (331, 340), (341, 360), (361, 400))}
                                                     for c in (P + "log2_wave_amp", P + "log2_dB_bg", P + "bg_pr_mid", P + "wv_pr_mid", P + "qre_0", P + "qim_0")}
out["p1024_max_abs_one_step_change_log2_wave_amp"] = {f"{lo}-{hi}": step_change("p1024_log2_wave_amp", lo, hi) for lo, hi in ((13, 320), (326, 330), (331, 340), (341, 360), (361, 400))}
# ΔB_bg の高い歩（1024 bit）
db = sorted(((float(r["p1024_log2_dB_bg"]), int(r["tau"])) for r in rows[1:]), reverse=True)
out["p1024_log2_dB_bg_top10"] = db[:10]
out["p1024_log2_dB_bg_n_steps_over"] = {str(th): sum(1 for v, _ in db if v > th) for th in (-9.0, -8.5, -8.0, -7.0)}
out["p1024_log2_dB_bg_by_100"] = {f"{lo}-{lo + 99}": {"min": min(float(r["p1024_log2_dB_bg"]) for r in rows[max(lo, 10):lo + 100]), "max": max(float(r["p1024_log2_dB_bg"]) for r in rows[max(lo, 10):lo + 100]),
                                  "mean": float(np.mean([float(r["p1024_log2_dB_bg"]) for r in rows[max(lo, 10):lo + 100]]))} for lo in (0, 100, 200, 300)}
out["p1024_log2_wave_amp_by_100"] = {f"{lo}-{lo + 99}": {"min": min(float(r["p1024_log2_wave_amp"]) for r in rows[max(lo, 13):lo + 100]), "max": max(float(r["p1024_log2_wave_amp"]) for r in rows[max(lo, 13):lo + 100]),
                                     "mean": float(np.mean([float(r["p1024_log2_wave_amp"]) for r in rows[max(lo, 13):lo + 100]]))} for lo in (0, 100, 200, 300)}
out["p1024_bg_pr_outer_lowest5"] = sorted((float(r["p1024_bg_pr_outer"]), int(r["tau"])) for r in rows)[:5]
# 波の振幅の振れ（1024 bit、τ = 13〜400）
y = col("p1024_log2_wave_amp")[13:401]
y0 = y - y.mean()
var = float(np.mean(y0 * y0))
ac = [(lag, float(np.mean(y0[:-lag] * y0[lag:]) / var)) for lag in range(1, 151)]
with open(D / "wave_amp_autocorr.tsv", "w", encoding="utf-8", newline="\n") as f:
    f.write("lag\tautocorrelation\n")
    for lag, a in ac:
        f.write(f"{lag}\t{a:.6f}\n")
sp = np.abs(np.fft.rfft(y0)) ** 2
fr = np.fft.rfftfreq(len(y0))
order = np.argsort(sp)[::-1]
with open(D / "wave_amp_fft.tsv", "w", encoding="utf-8", newline="\n") as f:
    f.write("frequency_per_step\tperiod_steps\tpower_fraction\n")
    for i in range(1, len(sp)):
        f.write(f"{fr[i]:.6f}\t{1 / fr[i]:.4f}\t{sp[i] / sp[1:].sum():.6e}\n")
out["wave_amp_oscillation_p1024_tau13_400"] = {
    "n": len(y), "mean_log2": float(y.mean()), "std_bits": float(math.sqrt(var)),
    "autocorr_lag1_to_10": [round(a, 4) for _, a in ac[:10]],
    "autocorr_top5": [(lag, round(a, 4)) for lag, a in sorted(ac, key=lambda z: -z[1])[:5]],
    "autocorr_max_abs_lag2_to_150": max(((lag, round(a, 4)) for lag, a in ac[1:]), key=lambda z: abs(z[1])),
    "fft_top8": [{"period_steps": round(float(1 / fr[i]), 3), "power_fraction": round(float(sp[i] / sp[1:].sum()), 5)} for i in order[:9] if i > 0][:8],
    "white_noise_reference": {"autocorr_2sigma": round(2 / math.sqrt(len(y)), 4), "mean_power_fraction_per_bin": round(1 / (len(sp) - 1), 5)},
}
(D / "summary_extremes.json").write_text(json.dumps(out, indent=1, ensure_ascii=False), encoding="utf-8")
print(json.dumps(out, ensure_ascii=False))
