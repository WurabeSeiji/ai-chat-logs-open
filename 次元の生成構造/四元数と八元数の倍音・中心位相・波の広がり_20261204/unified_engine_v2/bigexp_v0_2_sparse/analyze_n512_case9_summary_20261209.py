#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""9 件目（O8 ⊗ G8 ⊗ G8 に H4 の 16 ブロックの波）の per_step.tsv・outer_blocks.tsv から、md に書く要約の数値を出す（2026-12-09）。
走行はしない。出力: runs/n512_O8xG8xG8_h4_slices_wave_case9_20261209/summary_extremes.json
"""
import csv
import json
import pathlib

D = pathlib.Path(__file__).resolve().parent / "runs" / "n512_O8xG8xG8_h4_slices_wave_case9_20261209"
rows = list(csv.DictReader(open(D / "per_step.tsv", encoding="utf-8"), delimiter="\t"))
f = lambda r, c: float(r[c])


def ext(col, lo, hi=100):
    sel = [(f(r, col), int(r["tau"])) for r in rows if lo <= int(r["tau"]) <= hi]
    return {"min": min(sel), "max": max(sel)}


out = {
    "bg_pr_outer_tau0_100": ext("bg_pr_outer", 0),
    "bg_pr_mid_tau0_100": ext("bg_pr_mid", 0),
    "w_other_max": max(f(r, "w_other") for r in rows),
    "bg_off_o8_blocks_max": max(f(r, "bg_off_o8_blocks") for r in rows),
    "nz_values": sorted({int(r["nz"]) for r in rows}), "dom_nz_values": sorted({int(r["dom_nz"]) for r in rows}),
    "n_wave_cells_values": sorted({int(float(r["n_wave_cells"])) for r in rows}),
    "log2_dB_bg_tau1_100": ext("log2_dB_bg", 1), "log2_dB_bg_tau10_100": ext("log2_dB_bg", 10),
    "dB_bg_pr_outer_tau1_100": ext("dB_bg_pr_outer", 1), "dB_bg_h4_tau1_100": ext("dB_bg_h4", 1),
    "log2_wave_amp_tau0": f(rows[0], "log2_wave_amp"), "wave_amp_tau0": f(rows[0], "wave_amp"),
    "log2_wave_amp_tau2_100": ext("log2_wave_amp", 2), "wave_amp_tau2_100": ext("wave_amp", 2),
    "log2_wave_amp_tau2_12": ext("log2_wave_amp", 2, 12),
    "w_wave_tau0": f(rows[0], "w_wave"), "w_wave_tau2_100": ext("w_wave", 2),
    "wv_pr_outer_tau5_100": ext("wv_pr_outer", 5), "wv_pr_mid_tau1_100": ext("wv_pr_mid", 1),
    "wv_slices_B0_3_min_max": [min(f(r, f"wv_B{B}") for r in rows for B in range(4)), max(f(r, f"wv_B{B}") for r in rows for B in range(4))],
    "wv_slices_B4_7_max": max(f(r, f"wv_B{B}") for r in rows for B in range(4, 8)),
    "qabs_0_tau0": f(rows[0], "qabs_0"), "qabs_0_tau1_100": ext("qabs_0", 1), "cov_0_tau1_100": ext("cov_0", 1),
    "qabs_equal_in_4_slices_steps": sum(1 for r in rows if len({r[f"qabs_{B}"] for B in range(4)}) == 1),
    "raw_q_B1_equals_B0_even_steps": sum(1 for r in rows if int(r["tau"]) % 2 == 0 and all(r[f"qre_{B}"] == r["qre_0"] and r[f"qim_{B}"] == r["qim_0"] for B in (1, 2, 3))),
    "raw_q_B1_equals_minus_B0_odd_steps": sum(1 for r in rows if int(r["tau"]) % 2 == 1 and all(f(r, f"qre_{B}") == -f(r, "qre_0") and f(r, f"qim_{B}") == -f(r, "qim_0") for B in (1, 2, 3))),
    "sign_aligned_q_equal_in_4_slices_steps": sum(1 for r in rows if len({(r[f"qsre_{B}"], r[f"qsim_{B}"]) for B in range(4)}) == 1),
    "n_steps": len(rows),
}
ob = {}
for r in csv.DictReader(open(D / "outer_blocks.tsv", encoding="utf-8"), delimiter="\t"):
    if float(r["wave_channel_fraction"]) > 0:
        ob.setdefault(int(r["tau"]), []).append((float(r["wave_channel_fraction"]), r["outer"]))
out["wave_outer_blocks_count_by_tau"] = {t: len(ob[t]) for t in (0, 1, 2, 5, 10, 50, 100)}
out["wave_outer_block_fraction_min_max"] = {t: [min(ob[t])[0], max(ob[t])[0]] for t in (1, 2, 5, 10, 50, 100)}
out["wave_outer_blocks_tau100"] = sorted(o for _, o in ob[100])
(D / "summary_extremes.json").write_text(json.dumps(out, indent=1, ensure_ascii=False), encoding="utf-8")
print(json.dumps(out, indent=1, ensure_ascii=False))
