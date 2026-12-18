#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""読出し：N = 64 で、安定な 2×2×2 の配列を 32 個の添字の対に 1 個ずつ置いた走行（6 本、5000 歩、512 ビット）と、対角・入れ替えの 4 万歩の走行（2 本）。2026-12-18

走行: unified_engine_v2/bigexp_v0_4_sparse_seed_every_step/
  run_n64_2x2x2_stable_arrays_on_32_index_pairs_diagonal_swap_3_cycle_and_32_cycle_placements_20261218.py
  対 a（添字の値 {2a, 2a+1}）ごとに配列 1 を、i が対 a、k が対 σ(a)、j が対 a（または巡回の中で共通の対）に置く。
読むもの（保存した歩ごと）:
  - 0 でないマスの数。0 でないマスを 2×2×2 のかたまり（i//2, j//2, k//2）に分けた数と、8 マスそろったかたまりの数。
  - かたまりごとに (k の対 − i の対) mod 32 を取った度数（配列が i と k のどの対の組にいるか）。
  - かたまりごとに (j の対 − i の対) mod 32 の度数。
  - かたまりの符号の並びが、安定な配列 8 個のどれか（番号 1〜8）、どれでもないか（other）の度数。
  - 全マスの大きさの種類の数（60 桁で比べる）と log2(最小/最大)。
  割り算はこの読出しの中の比だけ。乱数は使わない。
出力: results/<このファイル名>.tsv と .txt
使い方: python3 このファイル
"""
import collections
import importlib.util
import pathlib
import sys

import mpmath

sys.set_int_max_str_digits(0)
sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
_spec = importlib.util.spec_from_file_location(
    "readout_first_ten",
    HERE / "readout_n64_base_point_state_with_the_2x2x2_array_changed_in_one_block_only_magnitudes_by_block_class_and_invariants_20261218.py")
R = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(R)          # read_state を使う
ENG = HERE / "unified_engine_v2" / "bigexp_v0_4_sparse_seed_every_step"
sys.path.insert(0, str(ENG))
import run_n8_period_2_sign_arrays_placed_on_the_8_cells_of_the_degenerate_states_no_seed_to_40000_20261216 as S16  # noqa: E402

STABLE = {s: n + 1 for n, s in enumerate(S16.stable_period_2_arrays())}
A = ENG / "runs" / "n64_2x2x2_stable_arrays_on_32_index_pairs_diagonal_swap_3_cycle_and_32_cycle_20261218"
B = ENG / "runs" / "n64_2x2x2_stable_arrays_on_32_index_pairs_3_cycle_and_32_cycle_with_j_common_inside_a_cycle_20261218"
L = ENG / "runs" / "n64_2x2x2_stable_arrays_on_32_index_pairs_diagonal_and_swap_to_40000_20261218"
RUNS = [(A / "diagonal", "diagonal"), (A / "swap", "swap"), (A / "three_cycle", "three_cycle"), (A / "cycle_of_32", "cycle_of_32"),
        (B / "three_cycle__j_common_in_each_cycle", "three_cycle__j_common_in_each_cycle"),
        (B / "cycle_of_32__j_in_pair_0", "cycle_of_32__j_in_pair_0"),
        (L / "diagonal", "diagonal__to_40000"), (L / "swap", "swap__to_40000")]
OUT = HERE / "results" / pathlib.Path(__file__).stem
TXT_TAUS = tuple(range(0, 21)) + (29, 30, 100, 101, 1000, 4750, 5000, 10000, 20000, 30000, 39999, 40000)


def cnt(c):
    return " ".join(f"{k}:{v}" for k, v in sorted(c.items(), key=lambda kv: (str(type(kv[0])), kv[0])))


def one(path):
    try:
        cells = R.read_state(path)
    except ValueError:                      # 0 でないマスが無い
        cells = {}
    row = {"nz": len(cells)}
    blocks = collections.defaultdict(dict)
    for (i, j, k), v in cells.items():
        blocks[(i // 2, j // 2, k // 2)][(i % 2, j % 2, k % 2)] = v
    full = {b: c for b, c in blocks.items() if len(c) == 8}
    row["blocks"] = len(blocks)
    row["blocks_with_all_8_cells"] = len(full)
    row["k_pair_minus_i_pair_mod_32"] = cnt(collections.Counter((b[2] - b[0]) % 32 for b in blocks))
    row["j_pair_minus_i_pair_mod_32"] = cnt(collections.Counter((b[1] - b[0]) % 32 for b in blocks))
    kinds = collections.Counter()
    for b, c in full.items():
        s = tuple(1 if c[(x, y, z)] > 0 else -1 for x in range(2) for y in range(2) for z in range(2))
        kinds[STABLE.get(s, "other")] += 1
    row["stable_array_number_of_the_blocks"] = cnt(kinds)
    if cells:
        mags = [abs(v) for v in cells.values()]
        g = max(mags)
        row["distinct_magnitudes_60_digits"] = len({mpmath.nstr(x / g, 60) for x in mags})
        row["log2_min_over_max"] = "%.12f" % float(mpmath.log(min(mags) / g, 2))
    else:
        row["distinct_magnitudes_60_digits"], row["log2_min_over_max"] = 0, "none"
    return row


def main():
    rows, txt = [], []
    for d, label in RUNS:
        states = sorted((d / "states").glob("state_tau_*.tri2"))
        txt.append(f"== {label}  saved states: {len(states)}")
        for p in states:
            tau = int(p.stem.split("_")[-1])
            row = {"run": label, "tau": tau}
            row.update(one(p))
            rows.append(row)
            if tau in TXT_TAUS:
                txt.append("  tau %5d nz %4d blocks %3d (full %3d) | k-i: %s | j-i: %s | arrays: %s | magnitudes %d, log2 min/max %s" % (
                    tau, row["nz"], row["blocks"], row["blocks_with_all_8_cells"], row["k_pair_minus_i_pair_mod_32"],
                    row["j_pair_minus_i_pair_mod_32"], row["stable_array_number_of_the_blocks"],
                    row["distinct_magnitudes_60_digits"], row["log2_min_over_max"]))
    head = list(rows[0].keys())
    OUT.parent.mkdir(exist_ok=True)
    with open(str(OUT) + ".tsv", "w", encoding="utf-8") as f:
        f.write("\t".join(head) + "\n")
        for row in rows:
            f.write("\t".join(str(row[h]) for h in head) + "\n")
    pathlib.Path(str(OUT) + ".txt").write_text("\n".join(txt) + "\n", encoding="utf-8")
    print("wrote", len(rows), "rows")


if __name__ == "__main__":
    main()
