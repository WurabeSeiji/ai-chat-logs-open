#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""読出し：N = 64 の基点の状態で、区画 (0,0,0) を空にした走行・配列を別の位置に動かした走行（6 本、512 ビット）。2026-12-18

走行: unified_engine_v2/bigexp_v0_4_sparse_seed_every_step/
  run_n64_base_point_state_with_one_block_emptied_or_with_the_array_moved_to_another_position_in_one_block_only_20261218.py
    block_000_emptied、block_000_array_moved_to_ik_23（i,k とも別の位置）
  run_n64_base_point_state_with_the_array_moved_in_one_block_to_a_position_sharing_part_of_the_inner_indices_20261218.py
    i_67__j_01__k_23、i_23__j_01__k_67、i_67__j_23__k_67（添字 1 本を丸ごと別の位置）、i_56__j_01__k_56（i,k で位置 6 だけ共有）
  背景は全 512 区画に安定な周期 2 の配列 1（位置 ik_67__j_01）。変更は初期値の 1 回だけ。
読むもの（保存した歩ごと。仮数部と 2 のべきを mpmath で読む。倍精度に直すのは最後に対数を書くときだけ）:
  マスを 4 つの組に分ける。
    bg     : 背景のマス（出発点の 4096 マスのうち区画 (0,0,0) の 8 マスを除く 4088 マス）
    bg000  : 区画 (0,0,0) の背景の位置の 8 マス（初期値で 0 にした位置。値が戻るかを見る）
    placed : 初期値で配列を置いた 8 マス（空にした走行には無い）
    born   : それ以外のマス（走行の中で 0 でなくなったマス）
  組ごとに、0 でないマスの数、大きさの最大と最小（全体の最大に対する log2、小数 12 桁）、異なる大きさの数（60 桁で比べる）。
  bg は、変えた区画と区画の番号を共有する添字の数（2 本・1 本・0 本）でも分けて最大と最小を書く。
  区画の番号は場所ではない。「同じ番号を何本持つか」で、遠近ではない。
  born は、内側の位置 (i mod 8, j mod 8, k mod 8) の組と区画の類ごとのマスの数を要約に書く。
  読み方によらない 2 次の量 I1 = Σ_p tr(M_p M_p)、I2 = Σ_p (tr M_p)² を二乗和 S2 で割った値。
  割り算はこの読出しの中だけで、走行には入っていない。乱数は使わない。
出力: results/<このファイル名>.tsv（走行 × 保存歩 × 1 行）と .txt（要約）
使い方: python3 このファイル   （走行の途中でも、保存済みの歩だけ読む）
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
_spec.loader.exec_module(R)          # read_state、block_class、WANT、PREC_READ を使う（計算は同じもの）

RUNS_ROOT = HERE / "unified_engine_v2" / "bigexp_v0_4_sparse_seed_every_step" / "runs"
RUNS = [
    (RUNS_ROOT / "n64_base_point_state_with_one_block_emptied_or_array_moved_in_one_block_only_20261218" / "block_000_emptied", None),
    (RUNS_ROOT / "n64_base_point_state_with_one_block_emptied_or_array_moved_in_one_block_only_20261218" / "block_000_array_moved_to_ik_23", ((2, 3), (0, 1), (2, 3))),
    (RUNS_ROOT / "n64_base_point_state_with_the_array_moved_in_one_block_sharing_part_of_the_inner_indices_20261218" / "block_000_array_moved_to__i_67__j_01__k_23", ((6, 7), (0, 1), (2, 3))),
    (RUNS_ROOT / "n64_base_point_state_with_the_array_moved_in_one_block_sharing_part_of_the_inner_indices_20261218" / "block_000_array_moved_to__i_23__j_01__k_67", ((2, 3), (0, 1), (6, 7))),
    (RUNS_ROOT / "n64_base_point_state_with_the_array_moved_in_one_block_sharing_part_of_the_inner_indices_20261218" / "block_000_array_moved_to__i_67__j_23__k_67", ((6, 7), (2, 3), (6, 7))),
    (RUNS_ROOT / "n64_base_point_state_with_the_array_moved_in_one_block_sharing_part_of_the_inner_indices_20261218" / "block_000_array_moved_to__i_56__j_01__k_56", ((5, 6), (0, 1), (5, 6))),
]
OUT = HERE / "results" / pathlib.Path(__file__).stem
START = set(R.WANT[0])
BG000 = {idx for idx in START if R.block_class(idx) == "IJK"}
BG = START - BG000
GROUPS = ["bg", "bg000", "placed", "born"]
SHARE = {"IJ": 2, "IK": 2, "JK": 2, "I": 1, "J": 1, "K": 1, "none": 0}
TXT_TAUS = (0, 1, 2, 3, 4, 5, 6, 8, 10, 20, 30, 50, 100, 200, 400, 1000, 2000, 3000, 4000, 5000)


def lg12(x):
    return "-inf" if x == 0 else "%.12f" % float(mpmath.log(x, 2))


def one_state(cells, placed):
    mags = {idx: abs(v) for idx, v in cells.items()}
    gmax = max(mags.values())
    by = {g: [] for g in GROUPS}
    bg_share = {2: [], 1: [], 0: []}
    born_kind = collections.Counter()
    for idx, a in mags.items():
        if idx in BG:
            by["bg"].append(a)
            bg_share[SHARE[R.block_class(idx)]].append(a)
        elif idx in BG000:
            by["bg000"].append(a)
        elif idx in placed:
            by["placed"].append(a)
        else:
            by["born"].append(a)
            born_kind[("inner_%d_%d_%d" % (idx[0] % 8, idx[1] % 8, idx[2] % 8), R.block_class(idx))] += 1
    row = {"nz": len(cells)}
    for g in GROUPS:
        v = by[g]
        row[f"{g}_cells"] = len(v)
        row[f"{g}_log2_max_over_global_max"] = lg12(max(v) / gmax) if v else "none"
        row[f"{g}_log2_min_over_global_max"] = lg12(min(v) / gmax) if v else "none"
        row[f"{g}_distinct_magnitudes_60_digits"] = len({mpmath.nstr(x / gmax, 60) for x in v})
    for s in (2, 1, 0):
        v = bg_share[s]
        row[f"bg_sharing_{s}_block_numbers_log2_max_over_global_max"] = lg12(max(v) / gmax) if v else "none"
        row[f"bg_sharing_{s}_block_numbers_log2_min_over_global_max"] = lg12(min(v) / gmax) if v else "none"
    S2 = mpmath.fsum(v * v for v in cells.values())
    I1 = mpmath.fsum(v * cells[(q, p, i)] for (i, p, q), v in cells.items() if (q, p, i) in cells)
    tr = {}
    for (i, p, q), v in cells.items():
        if i == q:
            tr[p] = tr.get(p, mpmath.mpf(0)) + v
    I2 = mpmath.fsum(t * t for t in tr.values())
    row["I1_over_S2"] = mpmath.nstr(I1 / S2, 15)
    row["I2_over_S2"] = mpmath.nstr(I2 / S2, 15)
    return row, born_kind


def main():
    rows, txt = [], []
    for d, pos in RUNS:
        placed = set() if pos is None else {(a, b, c) for a in pos[0] for b in pos[1] for c in pos[2]}
        states = sorted((d / "states").glob("state_tau_*.tri2"))
        txt.append(f"== {d.name}  saved states read: {len(states)}  last tau: {int(states[-1].stem.split('_')[-1])}")
        last_kind = None
        for p in states:
            tau = int(p.stem.split("_")[-1])
            row = {"run": d.name, "tau": tau}
            r, kind = one_state(R.read_state(p), placed)
            row.update(r)
            rows.append(row)
            last_kind = kind
            if tau in TXT_TAUS or p == states[-1]:
                txt.append("  tau %5d nz %5d | bg %d max %s min %s (share2 %s..%s, share1 %s..%s, share0 %s..%s) | bg000 %d %s..%s | placed %d %s..%s | born %d %s..%s kinds %d | I1/S2 %s I2/S2 %s" % (
                    tau, row["nz"], row["bg_cells"], row["bg_log2_max_over_global_max"], row["bg_log2_min_over_global_max"],
                    row["bg_sharing_2_block_numbers_log2_max_over_global_max"], row["bg_sharing_2_block_numbers_log2_min_over_global_max"],
                    row["bg_sharing_1_block_numbers_log2_max_over_global_max"], row["bg_sharing_1_block_numbers_log2_min_over_global_max"],
                    row["bg_sharing_0_block_numbers_log2_max_over_global_max"], row["bg_sharing_0_block_numbers_log2_min_over_global_max"],
                    row["bg000_cells"], row["bg000_log2_max_over_global_max"], row["bg000_log2_min_over_global_max"],
                    row["placed_cells"], row["placed_log2_max_over_global_max"], row["placed_log2_min_over_global_max"],
                    row["born_cells"], row["born_log2_max_over_global_max"], row["born_log2_min_over_global_max"],
                    row["born_distinct_magnitudes_60_digits"], row["I1_over_S2"], row["I2_over_S2"]))
        txt.append("  born cells at the last saved state, by inner position (i mod 8, j mod 8, k mod 8) and block class:")
        for (inner, cls), n in sorted(last_kind.items()):
            txt.append(f"    {inner}  {cls}: {n}")
        print(txt[0 if not rows else -1][:10], d.name, len(states), flush=True)
    head = list(rows[0].keys())
    OUT.parent.mkdir(exist_ok=True)
    with open(str(OUT) + ".tsv", "w", encoding="utf-8") as f:
        f.write("\t".join(head) + "\n")
        for row in rows:
            f.write("\t".join(str(row[h]) for h in head) + "\n")
    pathlib.Path(str(OUT) + ".txt").write_text("\n".join(txt) + "\n", encoding="utf-8")
    print("wrote", OUT.name, len(rows), "rows")


if __name__ == "__main__":
    main()
