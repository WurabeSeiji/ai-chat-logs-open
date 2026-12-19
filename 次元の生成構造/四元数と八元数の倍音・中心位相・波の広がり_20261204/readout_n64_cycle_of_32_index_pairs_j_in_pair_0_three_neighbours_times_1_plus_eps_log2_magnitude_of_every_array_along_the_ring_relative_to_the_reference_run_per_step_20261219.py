#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""読出し：N = 64、長さ 32 の巡回（j は対 0）に、1 マスの i・j・k の隣 3 マスを (1+ε) 倍にした走行。輪に沿った配列ごとの大きさを、基準の走行と比べて歩ごとに読む。2026-12-19

走行: unified_engine_v2/bigexp_v0_4_sparse_seed_every_step/
  run_n64_cycle_of_32_index_pairs_with_j_in_pair_0_and_the_three_neighbours_of_one_cell_times_1_plus_eps_different_or_equal_along_i_j_k_with_reference_20261219.py
  reference_no_change（基準）、different_eps_i_1over16__j_1over32__k_1over64（本番）、equal_eps_1over16_on_i_j_k（対照）
状態：i の対 a（a = 0..31）ごとに 2×2×2 の配列が 1 個ある（256 マス）。read_state は 12/18 の読出しと同じもの。
読むもの（歩ごと）:
  - 0 でないマスの数、配列（8 マスそろったかたまり）の数、(k の対 − i の対) mod 32 の種類。基準と同じ位置か。
  - 配列 a の 8 マスについて d = log2|x|（変更）− log2|x|（基準）。同じ位置のマスどうしで引く（割り算はこの読出しの中だけ）。
    配列ごとに d の平均・最大・最小。全体に共通の倍率は消していない（消すなら a どうしの差を見る）。
  - 符号が基準と違うマスの数。
  乱数は使わない。
出力: results/<このファイル名>.tsv（歩 × 配列 a）、_cells.tsv（τ ≤ 12 の全マスの d）、.txt（要約）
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
RUN = HERE / "unified_engine_v2" / "bigexp_v0_4_sparse_seed_every_step" / "runs" / "n64_cycle_of_32_index_pairs_j_in_pair_0_three_neighbours_of_one_cell_times_1_plus_eps_different_or_equal_along_i_j_k_with_reference_20261219"
NAMES = ["different_eps_i_1over16__j_1over32__k_1over64", "equal_eps_1over16_on_i_j_k"]
OUT = HERE / "results" / pathlib.Path(__file__).stem
TAUS = list(range(0, 201)) + [250, 300, 400, 500, 1000, 2000, 3000, 4000, 5000]
TXT_TAUS = list(range(0, 25)) + [32, 40, 48, 100, 200, 1000, 5000]


def f(x, n=6):
    return mpmath.nstr(x, n)


def main():
    rows, cellrows, txt = [], [], []
    for name in NAMES:
        txt.append(f"== {name}")
        txt.append("   tau  nz  arrays  k-i pair diff  same cells as reference  signs differing | d = log2|x| changed - reference, per array: max over arrays, min over arrays, array with max, array with min | d averaged over the 8 cells for arrays a = 0..31")
        for tau in TAUS:
            ref = R.read_state(RUN / "reference_no_change" / "states" / f"state_tau_{tau:06d}.tri2")
            ch = R.read_state(RUN / name / "states" / f"state_tau_{tau:06d}.tri2")
            same = set(ref) == set(ch)
            blocks = collections.defaultdict(dict)
            for (i, j, k), v in ch.items():
                blocks[(i // 2, j // 2, k // 2)][(i, j, k)] = v
            diffs = sorted({(b[2] - b[0]) % 32 for b in blocks})
            full = sum(1 for c in blocks.values() if len(c) == 8)
            sign_diff = sum(1 for c in ch if c in ref and (ch[c] > 0) != (ref[c] > 0)) if same else -1
            per = {}
            if same:
                for b, c in blocks.items():
                    d = [mpmath.log(abs(v), 2) - mpmath.log(abs(ref[idx]), 2) for idx, v in sorted(c.items())]
                    per[b[0]] = (sum(d) / len(d), max(d), min(d))
                    rows.append((name, tau, b[0], b[1], b[2], f(per[b[0]][0], 20), f(per[b[0]][1], 20), f(per[b[0]][2], 20)))
                    if tau <= 12:
                        for (idx, v), dd in zip(sorted(c.items()), d):
                            cellrows.append((name, tau, b[0], *idx, 1 if v > 0 else -1, f(dd, 20)))
            if tau in TXT_TAUS:
                if per:
                    amax = max(per, key=lambda a: per[a][0])
                    amin = min(per, key=lambda a: per[a][0])
                    prof = " ".join(f(per[a][0], 4) for a in range(32))
                    txt.append(f"  {tau:5d} {len(ch):4d} {full:3d}  {diffs}  {same}  {sign_diff} | {f(per[amax][0], 8)}  {f(per[amin][0], 8)}  a={amax}  a={amin} | {prof}")
                else:
                    txt.append(f"  {tau:5d} {len(ch):4d} {full:3d}  {diffs}  {same}")
        print(name, "done", flush=True)
    OUT.parent.mkdir(exist_ok=True)
    with open(str(OUT) + ".tsv", "w", encoding="utf-8") as fo:
        fo.write("run\ttau\ti_pair_a\tj_pair\tk_pair\td_mean_of_8_cells\td_max\td_min\n")
        for r in rows:
            fo.write("\t".join(str(x) for x in r) + "\n")
    with open(str(OUT) + "_cells.tsv", "w", encoding="utf-8") as fo:
        fo.write("run\ttau\ti_pair_a\ti\tj\tk\tsign\td\n")
        for r in cellrows:
            fo.write("\t".join(str(x) for x in r) + "\n")
    pathlib.Path(str(OUT) + ".txt").write_text("\n".join(txt) + "\n", encoding="utf-8")
    print("\n".join(txt))


main()
