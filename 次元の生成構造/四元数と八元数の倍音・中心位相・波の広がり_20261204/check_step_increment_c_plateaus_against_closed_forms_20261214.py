#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
1 歩ごとの増分 c の平らな区間の値を、閉じた形の候補と照合する。2026-12-14

  c(τ) = L(τ) − 3·L(τ−1),  L = log2( Σ x² )      （軌跡からの実測。倍精度）

候補（手計算で気づいた数字の組み合わせを、ここで桁数を付けて確かめる）:
  a      = 12 − 2·log2(6) = log2(4096/36)          … O8 の表のままの因子 1 個あたり
  g(δ)   = −2 − 2·log2(cosh δ)                      … 2×2×2 の 8 個（R(τ+1) = R³ ÷ (2 cosh δ) の 2 乗）
           δ = ln( |ξ+| / |ξ−| )。値は 12/13 の読出し（保存済み）から取る。ここでは当てはめない。

  N = 64   τ = 1..20      : −2a
  N = 64   τ = 362..5000  : −a + g(δ64)
  N = 512  τ = 1..20      : −3a
  N = 512  τ = 362..1710  : −2a + g(δ512)
  N = 512  τ = 1781..5000 : g(δ512)

入力:
  results/readout_sum_of_squares_step_increment_from_trajectory_20261214_N64.tsv / _N512.tsv
  results/readout_final_state_eight_reals_readings_20261213.json   （log2(|ξ+|/|ξ−|)）
出力:
  results/check_step_increment_c_plateaus_against_closed_forms_20261214.txt / .json

実測は倍精度の norm_log2 の差なので、c の信用できる桁は 1e-12 程度まで。
使い方: python3 check_step_increment_c_plateaus_against_closed_forms_20261214.py
"""
import csv
import json
import os
import statistics

from mpmath import mp, mpf, log, cosh

mp.dps = 40
HERE = os.path.dirname(os.path.abspath(__file__))
RES = os.path.join(HERE, "results")
OUT = os.path.join(RES, "check_step_increment_c_plateaus_against_closed_forms_20261214")


def load(n):
    d = {}
    with open(os.path.join(RES, f"readout_sum_of_squares_step_increment_from_trajectory_20261214_N{n}.tsv"),
              encoding="utf-8") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            d[int(row["tau"])] = float(row["c"])
    return d


def log2(x):
    return log(x) / log(2)


def main():
    data = {n: load(n) for n in (64, 512)}
    er = json.load(open(os.path.join(RES, "readout_final_state_eight_reals_readings_20261213.json"), encoding="utf-8"))["C"]
    lr = {}
    for key, n in (("N=64", 64), ("N=512 区画(55,0,55)", 512)):
        vals = [mpf(str(e["log2_ratio_xi"])) for e in er[key]]
        lr[n] = dict(first=vals[0], spread=max(vals) - min(vals), taus=[e["tau"] for e in er[key]])
    a = 12 - 2 * log2(mpf(6))

    def g(n):
        delta = lr[n]["first"] * log(2)
        return -2 - 2 * log2(cosh(delta))

    cases = [
        (64, 1, 20, "-2a", -2 * a),
        (64, 362, 5000, "-a + g(delta64)", -a + g(64)),
        (512, 1, 20, "-3a", -3 * a),
        (512, 362, 1710, "-2a + g(delta512)", -2 * a + g(512)),
        (512, 1781, 5000, "g(delta512)", g(512)),
    ]
    lines = ["# check_step_increment_c_plateaus_against_closed_forms_20261214.py",
             f"a = 12 - 2 log2 6 = {mp.nstr(a, 20)}    2^a = 4096/36 = {mp.nstr(mpf(4096) / 36, 15)}"]
    for n in (64, 512):
        lines.append(f"N={n}: log2(|xi+|/|xi-|) = {mp.nstr(lr[n]['first'], 20)} "
                     f"(readout of 2026-12-13 at tau = {lr[n]['taus']}, spread over those steps = {mp.nstr(lr[n]['spread'], 3)})"
                     f"   g = {mp.nstr(g(n), 20)}")
    lines.append("")
    lines.append("N / tau range / measured c: median, min, max over the range / candidate / candidate value / measured median - candidate")
    rec = []
    for n, t0, t1, name, val in cases:
        cs = [data[n][t] for t in range(t0, t1 + 1)]
        med, lo, hi = statistics.median(cs), min(cs), max(cs)
        diff = mpf(med) - val
        lines.append(f"N={n:<3} tau={t0}..{t1:<5} median {med:.12f}  min {lo:.12f}  max {hi:.12f}   "
                     f"{name:<18} = {mp.nstr(val, 16)}   diff = {mp.nstr(diff, 3)}")
        rec.append(dict(N=n, tau_from=t0, tau_to=t1, median=med, min=lo, max=hi, candidate=name,
                        candidate_value=mp.nstr(val, 20), diff=mp.nstr(diff, 6)))
    lines.append("")
    lines.append("Jumps (difference of plateau medians) against multiples of a:")
    med = {(r["N"], r["tau_from"]): r["median"] for r in rec}
    jumps = [
        ("N=64   tau 1..20 -> 362..5000", med[(64, 362)] - med[(64, 1)], "a + g(delta64)", a + g(64)),
        ("N=512  tau 1..20 -> 362..1710", med[(512, 362)] - med[(512, 1)], "a + g(delta512)", a + g(512)),
        ("N=512  tau 362..1710 -> 1781..5000", med[(512, 1781)] - med[(512, 362)], "2a", 2 * a),
        ("N=512 - N=64 at tau 1..20", med[(512, 1)] - med[(64, 1)], "-a", -a),
        ("N=512 - N=64 at tau 362..1710 / 362..5000", med[(512, 362)] - med[(64, 362)], "-a + g(delta512) - g(delta64)", -a + g(512) - g(64)),
    ]
    jrec = []
    for name, m, cname, cval in jumps:
        d = mpf(m) - cval
        lines.append(f"{name:<44} measured {m:.12f}   {cname:<30} = {mp.nstr(cval, 16)}   diff = {mp.nstr(d, 3)}"
                     f"   factor 2^measured = {mp.nstr(mpf(2) ** mpf(m), 10)}")
        jrec.append(dict(jump=name, measured=m, candidate=cname, candidate_value=mp.nstr(cval, 20), diff=mp.nstr(d, 6),
                         factor=mp.nstr(mpf(2) ** mpf(m), 12)))
    txt = "\n".join(lines) + "\n"
    with open(OUT + ".txt", "w", encoding="utf-8") as f:
        f.write(txt)
    with open(OUT + ".json", "w", encoding="utf-8") as f:
        json.dump(dict(a=mp.nstr(a, 30), plateaus=rec, jumps=jrec), f, indent=1, ensure_ascii=False)
    print(txt)


if __name__ == "__main__":
    main()
