#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""解析：遅い流れの式 dA/ds = JQ(A) は、走行の ε→0 の極限そのものか。種が 3 つとも同じ 3 本（1/16・1/32・1/64）を ε×τ が同じ点で ε→0 に外挿して、式と比べる。2026-12-19

前段:
  analysis_packed_state_with_seeds_on_pair_0_slow_flow_from_the_quadratic_term_…_20261219.py（build、flow、POS をそのまま読み込んで使う。m = 3）
  readout_n8_packed_8x8x8_long_run_to_40000_…_turning_points_20261219.py の出力 tsv（15 桁。マス (2,2,2)・(2,3,4) の偶数歩の u）
  readout_n8_packed_8x8x8_long_runs_equal_seeds_…_compared_at_equal_eps_times_tau_…_20261219.py（ε の 1 乗を除いた残りが ε に比例、まで確かめた）
問い: 残りが「式に入れていない次の次数の項」なら、走行の w = u/ε を ε→0 に外挿した値は式の A(s) に一致し、外挿の次数を上げるほど差が縮む。
計算（t = 20, 40, …, 3,840。s = t/32。走行 1/16 は τ = t、1/32 は τ = 2t、1/64 は τ = 4t）:
  w16 = 16 u(1/16, t)、w32 = 32 u(1/32, 2t)、w64 = 64 u(1/64, 4t)
  L1 = 2 w64 − w32            （ε の 1 次を消す外挿）
  L2 = (8 w64 − 6 w32 + w16)/3 （ε の 1 次と 2 次を消す外挿）
  c1 = (w16 − w32) × 32、(w32 − w64) × 64 … ε の 1 次の係数 2 通り（同じ関数になるか）
  A(s): 式の解。マス (2,2,2) は類 (2,2,2)、マス (2,3,4) は類 (2,3,2)。
  差は、その成分の |A| の最大（この範囲）で割って示す。割り算は 1/ε の換算とこの比だけ。乱数は使わない。
出力: results/<このファイル名>.tsv（全点）、.txt（要約）
使い方: python3 このファイル
"""
import importlib.util, pathlib, sys
import numpy as np
sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
_spec = importlib.util.spec_from_file_location("slow", HERE / "analysis_packed_state_with_seeds_on_pair_0_slow_flow_from_the_quadratic_term_of_the_two_step_map_on_the_19_unchanged_directions_predicted_beat_period_and_blow_up_for_m_3_31_255_20261219.py")
S = importlib.util.module_from_spec(_spec); _spec.loader.exec_module(S)
SRC = HERE / "results" / "readout_n8_packed_8x8x8_long_run_to_40000_three_neighbours_times_1_plus_eps_displacement_at_even_and_next_step_every_20_steps_static_swing_moving_parts_along_i_j_k_and_their_turning_points_20261219.tsv"
OUT = HERE / "results" / pathlib.Path(__file__).stem
RUNS = {16: "equal_eps_1over16_on_i_j_k", 32: "equal_eps_1over32_on_i_j_k", 64: "equal_eps_1over64_on_i_j_k"}
CELLS = {"u(2,2,2)_even": (2, 2, 2), "u(2,3,4)_even": (2, 3, 2)}
T_MAX = 3840


def main():
    data = {}
    with open(SRC, encoding="utf-8") as f:
        cols = f.readline().rstrip("\n").split("\t")
        for line in f:
            x = line.rstrip("\n").split("\t")
            data[(x[0], int(x[1]))] = x
    J, E, B, rank = S.build(3)
    sol = S.flow(E, J, B, (1.0, 1.0, 1.0), 2000.0)
    ts = np.arange(20, T_MAX + 1, 20)
    A = E @ sol.sol(ts / 32.0)
    txt, rows = [f"m = 3, rank of J = {rank}. t = 20 .. {T_MAX} ({len(ts)} points), s = t/32. flow blow-up at s = {sol.t[-1]:.4f}", ""], []
    for col, cls in CELLS.items():
        k = cols.index(col)
        w = {e: np.array([e * float(data[(RUNS[e], int(t) * (e // 16))][k]) for t in ts]) for e in RUNS}
        a = A[S.POS[cls]]
        scale = np.abs(a).max()
        L1 = 2 * w[64] - w[32]
        L2 = (8 * w[64] - 6 * w[32] + w[16]) / 3
        c1a, c1b = (w[16] - w[32]) * 32, (w[32] - w[64]) * 64
        txt.append(f"== {col}  (class {cls}),  max |A| in the range = {scale:.6e}")
        for name, v in (("w16 (eps = 1/16)", w[16]), ("w32 (eps = 1/32)", w[32]), ("w64 (eps = 1/64)", w[64]), ("L1 (first order removed)", L1), ("L2 (first and second removed)", L2)):
            d = np.abs(v - a) / scale
            txt.append(f"   |{name:30s} - A| / max|A|:  max {d.max():.3e}   median {np.median(d):.3e}")
        txt.append(f"   first-order coefficient c1, two ways: max |c1(16,32) - c1(32,64)| / max|c1| = {np.abs(c1a - c1b).max() / np.abs(c1b).max():.3e};   max |c1| / max |A| = {np.abs(c1b).max() / scale:.4f}")
        for i, t in enumerate(ts):
            rows.append((col, int(t), t / 32.0, a[i], w[16][i], w[32][i], w[64][i], L1[i], L2[i], c1a[i], c1b[i]))
    with open(str(OUT) + ".tsv", "w", encoding="utf-8") as f:
        f.write("cell\tt\ts\tA_flow\tw16\tw32\tw64\tL1\tL2\tc1_from_16_32\tc1_from_32_64\n")
        for r in rows:
            f.write(f"{r[0]}\t{r[1]}\t{r[2]:.5f}\t" + "\t".join(f"{x:.12e}" for x in r[3:]) + "\n")
    pathlib.Path(str(OUT) + ".txt").write_text("\n".join(txt) + "\n", encoding="utf-8")
    print("\n".join(txt))


if __name__ == "__main__":
    main()
