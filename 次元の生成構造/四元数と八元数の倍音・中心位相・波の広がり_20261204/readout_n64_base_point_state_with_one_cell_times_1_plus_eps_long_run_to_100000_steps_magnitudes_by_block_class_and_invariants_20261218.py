#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""読出し：N = 64 の基点の状態で 1 マスを (1+ε) 倍にした走行の、10 万歩までの長い走行（3 本、512 ビット）。2026-12-18

走行: unified_engine_v2/bigexp_v0_4_sparse_seed_every_step/
  run_n64_base_point_state_with_one_cell_times_1_plus_eps_in_one_block_long_run_to_100000_steps_20261218.py
読む量は 5000 歩の走行の読出しと同じ（同じ関数 one_state を使う）:
  readout_n64_base_point_state_with_the_2x2x2_array_changed_in_one_block_only_magnitudes_by_block_class_and_invariants_20261218.py
  0 でないマスの数、出発点の 4096 マスか、log2(最小/最大)、区画の類ごとの最大・最小・大きさの種類、背景と同じ符号のマスの数、
  I1/S2、I2/S2（割り算はこの読出しの中だけ）。
走行の途中でも、保存済みの歩だけ読む（走行が進んだら回し直す）。
出力: results/<このファイル名>.tsv
使い方: python3 このファイル
"""
import importlib.util
import pathlib
import sys

sys.set_int_max_str_digits(0)
sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
_spec = importlib.util.spec_from_file_location(
    "readout_first_ten",
    HERE / "readout_n64_base_point_state_with_the_2x2x2_array_changed_in_one_block_only_magnitudes_by_block_class_and_invariants_20261218.py")
R = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(R)
RUNS = (HERE / "unified_engine_v2" / "bigexp_v0_4_sparse_seed_every_step" / "runs"
        / "n64_base_point_state_with_one_cell_times_1_plus_eps_in_one_block_long_run_to_100000_steps_20261218")
OUT = HERE / "results" / pathlib.Path(__file__).stem


def main():
    rows = []
    for d in sorted(p for p in RUNS.iterdir() if p.name.startswith("block_000_")):
        states = sorted((d / "states").glob("state_tau_*.tri2"))
        for p in states:
            tau = int(p.stem.split("_")[-1])
            if tau < 5000 and tau not in (0, 1, 2, 10, 100, 1000):
                continue                      # 5000 歩までは前の読出しにある。照合用に数点だけ読む
            row = {"run": d.name, "tau": tau}
            row.update(R.one_state(R.read_state(p), tau))
            rows.append(row)
        print(d.name, len(states), flush=True)
    head = list(rows[0].keys())
    OUT.parent.mkdir(exist_ok=True)
    with open(str(OUT) + ".tsv", "w", encoding="utf-8") as f:
        f.write("\t".join(head) + "\n")
        for row in rows:
            f.write("\t".join(str(row[h]) for h in head) + "\n")
    print("wrote", len(rows), "rows")


if __name__ == "__main__":
    main()
