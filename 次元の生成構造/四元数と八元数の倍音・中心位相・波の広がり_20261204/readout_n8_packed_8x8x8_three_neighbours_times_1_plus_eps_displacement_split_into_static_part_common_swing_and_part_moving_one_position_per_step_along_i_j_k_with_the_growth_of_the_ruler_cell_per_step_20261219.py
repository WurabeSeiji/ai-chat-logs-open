#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""読出し：びっちり詰めた 8×8×8 の変位を「動かない成分・全体の往復・1 歩で位置 1 つ進む成分」に分け、物差しのマスの毎歩の伸びと並べる。2026-12-19

走行（どれも保存済み。新しい走行はしない）: unified_engine_v2/bigexp_v0_4_sparse_seed_every_step/runs/
  基準  n8_all_64_positions_filled_with_the_stable_2x2x2_array_to_100_steps_20261218
  変更  …three_neighbours…_20261219 の different_eps_i_1over16__j_1over32__k_1over64（本番）と equal_eps_1over16_on_i_j_k（対照）、
        12/18 の cell_000_times_1_plus_1over16
変位 u と load は 12/18 の読出し（…displacement_of_every_cell_from_the_reference_run…_20261218.py）と同じ。
      u_c(τ) = [x_c / x_r]（変更）÷ [x_c / x_r]（基準）− 1、物差しのマス r = (7,7,7)。
分け方（割り算はこの読出しの中だけ。乱数は使わない）:
  添字 d（i・j・k のどれか）の値が 2a（偶の位置）と 2a+1（奇の位置）の 2 マス、偶数歩 τ と次の歩 τ+1 の 4 つの値
      A = u(偶, τ)、B = u(奇, τ)、C = u(偶, τ+1)、D = u(奇, τ+1)
  を、4 つの和と差に分ける（4 で割るだけ。足し戻すと元の 4 つになる）。
      mean   = (A+B+C+D)/4      4 つに共通の分
      static = (B+D−A−C)/4      位置だけで決まる分（歩によらない段差）
      swing  = (A+B−C−D)/4      歩だけで決まる分（2 マスが同じ向きに往復）
      moving = (A+D−B−C)/4      位置と歩を 1 つずつ進めると同じ値になる分（1 歩で位置 1 つ進む。周期 2 なので向きは区別できない）
  moving だけなら C = B かつ D = A。そこで C−B と D−A も書く。
  マスの組：(1) 種の対 d∈{0,1}、ほかの添字 0。(2) 別の対 d∈{2,3}、ほかの添字 0。(3) 別の対 d∈{2,3}、ほかの添字 2。
拡大：物差しのマスの大きさ log2|x_r(τ)|（基準の走行）、その 1 歩の伸び、変更した走行と基準の差。
出力: results/<このファイル名>.tsv（成分。全ての偶数歩）、_growth.tsv（拡大）、.txt（要約）
使い方: python3 このファイル
"""
import importlib.util, pathlib, sys
import mpmath
sys.set_int_max_str_digits(0)
sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
_spec = importlib.util.spec_from_file_location("readout_1218", HERE / "readout_n8_packed_8x8x8_cell_000_times_1_plus_eps_displacement_of_every_cell_from_the_reference_run_at_every_step_and_frames_for_the_viewer_20261218.py")
Q = importlib.util.module_from_spec(_spec); _spec.loader.exec_module(Q)
NEW = Q.RUNS_DIR / "n8_all_64_positions_filled_and_three_neighbours_of_cell_000_times_1_plus_eps_different_or_equal_along_i_j_k_to_100_steps_20261219"
RUNS = [NEW / "different_eps_i_1over16__j_1over32__k_1over64", NEW / "equal_eps_1over16_on_i_j_k", Q.CH / "cell_000_times_1_plus_1over16"]
OUT = HERE / "results" / pathlib.Path(__file__).stem
FAMILIES = [("seed pair, others 0", 0, 0), ("other pair, others 0", 2, 0), ("other pair, others 2", 2, 2)]
TXT_TAUS = (2, 4, 10, 50, 98)


def cell(d, v, other):
    c = [other] * 3
    c[d] = v
    return tuple(c)


def absolute(tri):
    _, E, (m, e) = tri
    return mpmath.log(abs(m), 2) + e + E


def main():
    ref_states = [Q.load(Q.REF / f"state_tau_{t:06d}.tri2") for t in range(101)]
    ref_abs = [absolute(s) for s in ref_states]
    rows, grow, txt = [], [], []
    for d_run in RUNS:
        ch_states = [Q.load(d_run / "states" / f"state_tau_{t:06d}.tri2") for t in range(101)]
        u = [{idx: ch_states[t][0][idx] / ref_states[t][0][idx] - 1 for idx in ref_states[t][0]} for t in range(101)]
        ch_abs = [absolute(s) for s in ch_states]
        for t in range(101):
            grow.append((d_run.name, t, mpmath.nstr(ref_abs[t], 25), mpmath.nstr(ref_abs[t] - ref_abs[t - 1], 25) if t else "",
                         mpmath.nstr(ch_abs[t] - ref_abs[t], 20), mpmath.nstr((ch_abs[t] - ref_abs[t]) - (ch_abs[t - 1] - ref_abs[t - 1]), 12) if t else ""))
        txt.append(f"== {d_run.name}")
        for fam, base, other in FAMILIES:
            for d, name in enumerate("ijk"):
                for tau in range(2, 100, 2):
                    A, B = u[tau][cell(d, base, other)], u[tau][cell(d, base + 1, other)]
                    C, D = u[tau + 1][cell(d, base, other)], u[tau + 1][cell(d, base + 1, other)]
                    comp = [(A + B + C + D) / 4, (B + D - A - C) / 4, (A + B - C - D) / 4, (A + D - B - C) / 4, C - B, D - A]
                    rows.append((d_run.name, fam, name, tau) + tuple(mpmath.nstr(x, 20) for x in (A, B, C, D)) + tuple(mpmath.nstr(x, 20) for x in comp))
                    if tau in TXT_TAUS:
                        txt.append(f"  {fam:22s} {name} tau {tau:2d}: mean {mpmath.nstr(comp[0], 10):>16s}  static {mpmath.nstr(comp[1], 10):>16s}  swing {mpmath.nstr(comp[2], 10):>16s}  moving {mpmath.nstr(comp[3], 10):>16s}  C-B {mpmath.nstr(comp[4], 6):>13s}  D-A {mpmath.nstr(comp[5], 6):>13s}")
        txt.append("  ruler cell: log2|x_r| changed - reference, tau 0,1,2,3,4,50,100: " + "  ".join(mpmath.nstr(ch_abs[t] - ref_abs[t], 10) for t in (0, 1, 2, 3, 4, 50, 100)))
        print(d_run.name, "done", flush=True)
    txt.append("== reference run, ruler cell (7,7,7)")
    txt.append("  log2|x_r(tau)|, tau 0..6: " + "  ".join(mpmath.nstr(ref_abs[t], 15) for t in range(7)))
    txt.append("  growth per step log2|x_r(tau)| - log2|x_r(tau-1)|, tau 1..6, 50, 100: " + "  ".join(mpmath.nstr(ref_abs[t] - ref_abs[t - 1], 15) for t in (1, 2, 3, 4, 5, 6, 50, 100)))
    with open(str(OUT) + ".tsv", "w", encoding="utf-8") as f:
        f.write("run\tfamily\tindex\ttau_even\tA_even_pos_tau\tB_odd_pos_tau\tC_even_pos_tau+1\tD_odd_pos_tau+1\tmean\tstatic\tswing\tmoving\tC_minus_B\tD_minus_A\n")
        for r in rows:
            f.write("\t".join(str(x) for x in r) + "\n")
    with open(str(OUT) + "_growth.tsv", "w", encoding="utf-8") as f:
        f.write("run\ttau\tlog2_abs_ruler_reference\tgrowth_per_step_reference\tlog2_abs_ruler_changed_minus_reference\tits_change_per_step\n")
        for r in grow:
            f.write("\t".join(str(x) for x in r) + "\n")
    pathlib.Path(str(OUT) + ".txt").write_text("\n".join(txt) + "\n", encoding="utf-8")
    print("\n".join(txt))

main()
