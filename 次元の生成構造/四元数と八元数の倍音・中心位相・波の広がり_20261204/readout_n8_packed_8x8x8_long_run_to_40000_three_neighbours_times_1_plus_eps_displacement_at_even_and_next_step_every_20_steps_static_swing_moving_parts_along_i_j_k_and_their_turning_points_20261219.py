#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""読出し：びっちり詰めた 8×8×8 の 4 万歩の走行（基準・本番・対照）。偶数歩と次の歩の変位を 20 歩おきに読み、長い周期のうなりがあるかを見る。2026-12-19

走行: unified_engine_v2/bigexp_v0_4_sparse_seed_every_step/
  run_n8_all_64_positions_filled_with_the_stable_2x2x2_array_reference_and_three_neighbours_of_cell_000_times_1_plus_eps_different_or_equal_along_i_j_k_long_run_to_40000_steps_20261219.py
  reference_no_change（基準）、different_eps_i_1over16__j_1over32__k_1over64（本番）、equal_eps_1over16_on_i_j_k（対照）
  run_n8_all_64_positions_filled_with_the_stable_2x2x2_array_and_three_neighbours_of_cell_000_times_1_plus_eps_equal_eps_1over32_and_1over64_long_run_to_40000_steps_20261219.py
  equal_eps_1over32_on_i_j_k、equal_eps_1over64_on_i_j_k（3 つとも同じ種で大きさだけ小さくした 2 本。あとから足した。基準は上の走行のもの）
  run_n8_…_times_1_minus_eps_equal_1over16_and_different_1over16_1over32_1over64_long_run_to_40000_steps_20261219.py
  equal_minus_eps_1over16_on_i_j_k、different_minus_eps_i_1over16__j_1over32__k_1over64（種の符号を反転した 2 本。あとから足した）
変位 u と load は 12/18 の読出しと同じ（物差しのマス (7,7,7)、u_c = [x_c/x_r]（変更）÷[x_c/x_r]（基準）− 1）。
分け方は同じ日の読出し（…static_part_common_swing_and_part_moving…_20261219.py）と同じ:
  添字 d の偶の位置・奇の位置、偶数歩 τ と τ+1 の 4 つの値 A, B, C, D から
  mean = (A+B+C+D)/4、static = (B+D−A−C)/4、swing = (A+B−C−D)/4、moving = (A+D−B−C)/4
  マスの組：別の対 d∈{2,3}、ほかの添字 0 ／ ほかの添字 2。
読むもの（τ = 0, 20, 40, …）: 0 でないマスの数、基準と符号が違うマスの数、|u| の最大、上の 4 成分（i・j・k）、
  マス (2,2,2)・(2,3,4) の u（偶数歩と次の歩）。各系列について、向きが変わる歩（増加から減少、またはその逆）を数える。
  割り算はこの読出しの中だけ。乱数は使わない。
出力: results/<このファイル名>.tsv（全系列）、.txt（要約）
使い方: python3 このファイル
"""
import importlib.util, pathlib, sys
import mpmath
sys.set_int_max_str_digits(0)
sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
_spec = importlib.util.spec_from_file_location("readout_1218", HERE / "readout_n8_packed_8x8x8_cell_000_times_1_plus_eps_displacement_of_every_cell_from_the_reference_run_at_every_step_and_frames_for_the_viewer_20261218.py")
Q = importlib.util.module_from_spec(_spec); _spec.loader.exec_module(Q)
RUN = Q.RUNS_DIR / "n8_all_64_positions_filled_reference_and_three_neighbours_of_cell_000_times_1_plus_eps_different_or_equal_along_i_j_k_long_run_to_40000_steps_20261219"
RUN2 = Q.RUNS_DIR / "n8_all_64_positions_filled_and_three_neighbours_of_cell_000_times_1_plus_eps_equal_eps_1over32_and_1over64_long_run_to_40000_steps_20261219"
RUN3 = Q.RUNS_DIR / "n8_all_64_positions_filled_and_three_neighbours_of_cell_000_times_1_minus_eps_equal_and_different_long_run_to_40000_steps_20261219"
DIRS = {"different_eps_i_1over16__j_1over32__k_1over64": RUN, "equal_eps_1over16_on_i_j_k": RUN,
        "equal_eps_1over32_on_i_j_k": RUN2, "equal_eps_1over64_on_i_j_k": RUN2,
        "equal_minus_eps_1over16_on_i_j_k": RUN3, "different_minus_eps_i_1over16__j_1over32__k_1over64": RUN3}
NAMES = list(DIRS)
OUT = HERE / "results" / pathlib.Path(__file__).stem
STEP = 20
SHOW = (0, 100, 1000, 2000, 5000, 10000, 15000, 20000, 25000, 30000, 35000, 39980)


def cell(d, v, other):
    c = [other] * 3
    c[d] = v
    return tuple(c)


def disp(name, tau):
    ref, _, _ = Q.load(RUN / "reference_no_change" / "states" / f"state_tau_{tau:06d}.tri2")
    ch, _, _ = Q.load(DIRS[name] / name / "states" / f"state_tau_{tau:06d}.tri2")
    same = set(ref) == set(ch)
    u = {idx: ch[idx] / ref[idx] - 1 for idx in ref if idx in ch}
    return u, len(ch), same, sum(1 for v in u.values() if v < -1)


def main():
    last = max(int(p.stem.split("_")[-1]) for p in (RUN / "reference_no_change" / "states").glob("state_tau_*.tri2"))
    taus = [t for t in range(0, last, STEP)]
    cols, table, txt = None, [], []
    for name in NAMES:
        series = []
        for tau in taus:
            u0, nz, same, sd0 = disp(name, tau)
            u1, _, same1, sd1 = disp(name, tau + 1)
            row = {"nz": nz, "same_cells": int(same and same1), "sign_differs_even": sd0, "sign_differs_next": sd1,
                   "max_abs_u_even": max(abs(v) for v in u0.values()), "max_abs_u_next": max(abs(v) for v in u1.values())}
            for other in (0, 2):
                for d, nm in enumerate("ijk"):
                    A, B = u0[cell(d, 2, other)], u0[cell(d, 3, other)]
                    C, D = u1[cell(d, 2, other)], u1[cell(d, 3, other)]
                    for key, val in (("mean", (A + B + C + D) / 4), ("static", (B + D - A - C) / 4), ("swing", (A + B - C - D) / 4), ("moving", (A + D - B - C) / 4)):
                        row[f"{key}_{nm}_others{other}"] = val
            for c in ((2, 2, 2), (2, 3, 4)):
                row[f"u{c}_even".replace(" ", "")] = u0[c]
                row[f"u{c}_next".replace(" ", "")] = u1[c]
            series.append(row)
        cols = list(series[0])
        for tau, row in zip(taus, series):
            table.append([name, tau] + [row[c] if isinstance(row[c], int) else mpmath.nstr(row[c], 15) for c in cols])
        txt.append(f"== {name}  (tau = 0, {STEP}, ... , {taus[-1]}; {len(taus)} points)")
        txt.append(f"  nonzero cells: {sorted({r['nz'] for r in series})}   same cells as reference at all read steps: {all(r['same_cells'] for r in series)}   cells with sign different from reference: max {max(max(r['sign_differs_even'], r['sign_differs_next']) for r in series)}")
        for c in cols[4:]:
            v = [r[c] for r in series]
            turns = [taus[n] for n in range(1, len(v) - 1) if (v[n] - v[n - 1]) * (v[n + 1] - v[n]) < 0]
            txt.append(f"  {c:26s} min {mpmath.nstr(min(v), 8):>14s} max {mpmath.nstr(max(v), 8):>14s}  turning points: {len(turns)}  first: {turns[:8]}")
            txt.append("       " + "  ".join(f"{t}:{mpmath.nstr(v[taus.index(t)], 7)}" for t in SHOW if t in taus))
        print(name, "done", flush=True)
    with open(str(OUT) + ".tsv", "w", encoding="utf-8") as f:
        f.write("run\ttau_even\t" + "\t".join(cols) + "\n")
        for r in table:
            f.write("\t".join(str(x) for x in r) + "\n")
    pathlib.Path(str(OUT) + ".txt").write_text("\n".join(txt) + "\n", encoding="utf-8")
    print("\n".join(txt))


if __name__ == "__main__":
    main()
