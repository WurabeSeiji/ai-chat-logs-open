#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""読出し：長さ 32 の巡回の走行で、配列ごとの大きさの差 d が「3 個の配列の和」の規則に従うかを確かめる。2026-12-19

入力: results/readout_n64_cycle_of_32_index_pairs_j_in_pair_0_three_neighbours_times_1_plus_eps_log2_magnitude_of_every_array_along_the_ring_relative_to_the_reference_run_per_step_20261219.tsv
      （d = log2|x|（変更）− log2|x|（基準）の、配列 a の 8 マスの平均）
確かめる規則（Tri(T)_ijk = Σ T_ipq T_qjr T_rpk で、i が対 a、q が対 a+δ、r が対 a+2δ、k が対 a+3δ になることから）:
      d_{τ+1}(a) = d_τ(a) + d_τ(a+δ_τ) + d_τ(a+2δ_τ)   (mod 32)、δ_τ = 3^τ（k の対 − i の対）
  8 マスの平均どうしの式なので、配列の中の 8 マスの違いのぶんだけ外れる。その外れを書く。割り算は比（外れ ÷ 値）だけ。乱数は使わない。
出力: results/<このファイル名>.txt
使い方: python3 このファイル
"""
import pathlib
import mpmath
mpmath.mp.prec = 200
HERE = pathlib.Path(__file__).resolve().parent
IN = HERE / "results" / "readout_n64_cycle_of_32_index_pairs_j_in_pair_0_three_neighbours_times_1_plus_eps_log2_magnitude_of_every_array_along_the_ring_relative_to_the_reference_run_per_step_20261219.tsv"
OUT = HERE / "results" / (pathlib.Path(__file__).stem + ".txt")
d = {}
for line in IN.read_text(encoding="utf-8").splitlines()[1:]:
    run, tau, a, jp, kp, mean, mx, mn = line.split("\t")
    d[(run, int(tau), int(a))] = (mpmath.mpf(mean), (int(kp) - int(a)) % 32)
txt = []
for run in sorted({k[0] for k in d}):
    txt.append(f"== {run}")
    txt.append("  tau -> tau+1  delta  max |d| at tau+1   max |observed - rule|   (max difference) / (max |d|)   array with the largest difference")
    for tau in range(0, 16):
        delta = d[(run, tau, 0)][1]
        assert delta == pow(3, tau, 32)
        obs = [d[(run, tau + 1, a)][0] for a in range(32)]
        rule = [d[(run, tau, a)][0] + d[(run, tau, (a + delta) % 32)][0] + d[(run, tau, (a + 2 * delta) % 32)][0] for a in range(32)]
        diff = [abs(o - r) for o, r in zip(obs, rule)]
        big = max(abs(o) for o in obs)
        w = max(range(32), key=lambda a: diff[a])
        txt.append(f"  {tau:2d} -> {tau + 1:2d}   {delta:2d}   {mpmath.nstr(big, 8):>12s}   {mpmath.nstr(max(diff), 6):>12s}   {mpmath.nstr(max(diff) / big, 4):>10s}   a={w}")
OUT.write_text("\n".join(txt) + "\n", encoding="utf-8")
print("\n".join(txt))
