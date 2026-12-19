#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""読出し：長さ 32 の巡回の走行で、輪に沿った大きさの差 d を波数ごとに分け、1 歩の倍率と位相の進みを式と比べる。2026-12-19

入力: results/readout_n64_cycle_of_32_index_pairs_j_in_pair_0_three_neighbours_times_1_plus_eps_log2_magnitude_of_every_array_along_the_ring_relative_to_the_reference_run_per_step_20261219.tsv
      （d_τ(a) = log2|x|（変更）− log2|x|（基準）の、配列 a の 8 マスの平均。a = 0..31）
式: d_{τ+1}(a) = d_τ(a) + d_τ(a+δ) + d_τ(a+2δ)、δ = 3^τ (mod 32) から、輪の波数 p（p = 0..31）の成分
      c_τ(p) = Σ_a d_τ(a) exp(−2πi p a / 32)
    は 1 歩で
      c_{τ+1}(p) = exp(iκ) (1 + 2 cos κ) c_τ(p)、  κ = 2π p δ / 32   （拡大に乗った目盛り y = a/δ での波数）
    になる。exp(iκ) が「隣 1 個ぶん進む」、1 + 2 cos κ が「左右に広がる」。p = 0 は 3 倍。
読むもの: 比 c_{τ+1}(p) / c_τ(p)（割り算はこの読出しの中だけ）の絶対値と偏角、式の値、その差。乱数は使わない。
出力: results/<このファイル名>.tsv（走行 × 歩 × p）、.txt（要約）
使い方: python3 このファイル
"""
import pathlib
import mpmath
mpmath.mp.prec = 200
HERE = pathlib.Path(__file__).resolve().parent
IN = HERE / "results" / "readout_n64_cycle_of_32_index_pairs_j_in_pair_0_three_neighbours_times_1_plus_eps_log2_magnitude_of_every_array_along_the_ring_relative_to_the_reference_run_per_step_20261219.tsv"
OUT = HERE / "results" / pathlib.Path(__file__).stem
TAUS = range(0, 9)
SHOW = (0, 1, 2, 3, 5, 8, 16)
d = {}
for line in IN.read_text(encoding="utf-8").splitlines()[1:]:
    run, tau, a, jp, kp, mean, mx, mn = line.split("\t")
    d[(run, int(tau), int(a))] = mpmath.mpf(mean)


def comp(run, tau, p):
    return sum(d[(run, tau, a)] * mpmath.expj(-2 * mpmath.pi * p * a / 32) for a in range(32))


def deg(z):
    return mpmath.arg(z) * 180 / mpmath.pi


rows, txt = [], []
for run in sorted({k[0] for k in d}):
    txt.append(f"== {run}")
    for tau in TAUS:
        delta = pow(3, tau, 32)
        worst, lines = 0, []
        for p in range(32):
            kappa = 2 * mpmath.pi * ((p * delta) % 32) / 32
            pred = mpmath.expj(kappa) * (1 + 2 * mpmath.cos(kappa))
            obs = comp(run, tau + 1, p) / comp(run, tau, p)
            err = abs(obs - pred)
            worst = max(worst, err)
            rows.append((run, tau, p, (p * delta) % 32, mpmath.nstr(abs(obs), 12), mpmath.nstr(deg(obs), 10), mpmath.nstr(abs(pred), 12), mpmath.nstr(deg(pred), 10), mpmath.nstr(err, 6)))
            if p in SHOW:
                lines.append(f"     p={p:2d} (comoving {(p * delta) % 32:2d}): observed |ratio| {mpmath.nstr(abs(obs), 7):>10s} angle {mpmath.nstr(deg(obs), 6):>9s} deg | formula {mpmath.nstr(abs(pred), 7):>10s} {mpmath.nstr(deg(pred), 6):>9s} deg | |difference| {mpmath.nstr(err, 4)}")
        txt.append(f"  tau {tau} -> {tau + 1}, delta = {delta}: largest |observed - formula| over the 32 wavenumbers = {mpmath.nstr(worst, 6)}")
        txt.extend(lines)
with open(str(OUT) + ".tsv", "w", encoding="utf-8") as f:
    f.write("run\ttau\tp\tp_delta_mod_32\tobserved_abs\tobserved_angle_deg\tformula_abs\tformula_angle_deg\tabs_difference\n")
    for r in rows:
        f.write("\t".join(str(x) for x in r) + "\n")
pathlib.Path(str(OUT) + ".txt").write_text("\n".join(txt) + "\n", encoding="utf-8")
print("\n".join(txt))
