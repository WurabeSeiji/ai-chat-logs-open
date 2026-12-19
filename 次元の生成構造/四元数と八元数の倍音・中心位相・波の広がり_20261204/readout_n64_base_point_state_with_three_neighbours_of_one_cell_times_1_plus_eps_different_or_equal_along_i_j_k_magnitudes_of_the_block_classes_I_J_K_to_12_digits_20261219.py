#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""読出し：N = 64 の基点の状態で、1 区画の 1 マスの 3 つの隣を (1+ε) 倍にした走行（2 本、5000 歩、512 ビット）。2026-12-19

走行: unified_engine_v2/bigexp_v0_4_sparse_seed_every_step/
  run_n64_base_point_state_with_the_three_neighbours_of_one_cell_in_one_block_times_1_plus_eps_different_or_equal_along_i_j_k_20261219.py
    different_eps_i_1over16__j_1over32__k_1over64（本番：i・j・k の隣で ε が違う）
    equal_eps_1over16_on_i_j_k（対照：3 つとも ε = 1/16）
  比較のために、12/18 の「1 マス (6,0,6) だけ (1+1/16) 倍」の走行も同じ関数で読む（状態ファイルが手元にあるときだけ）。
問い：区画の類 I・J・K（変えた区画 (0,0,0) と区画の番号を 1 本だけ共有する区画）の大きさが 3 つとも違う値になるか。
読むもの（保存した歩ごと。計算は 12/18 の読出し
  readout_n64_base_point_state_with_the_2x2x2_array_changed_in_one_block_only_magnitudes_by_block_class_and_invariants_20261218.py
  の read_state・block_class・one_state をそのまま使う。量は同じで、桁数だけ増やす）:
  - 12/18 の読出しと同じ行（0 でないマスの数、背景と同じ符号のマスの数、I1/S2、I2/S2 など）。
  - 8 つの類ごとに、マスの大きさの最大と最小を全体の最大に対する log2 で小数 12 桁（12/18 は 6 桁）。
  - I と K、I と J、J と K の類の最大どうしの差（log2 の差、小数 12 桁）。
  区画の番号は場所ではない。類は「変えた区画と同じ番号を何本持つか」で、遠近ではない。
  割り算はこの読出しの中だけで、走行には入っていない。乱数は使わない。
出力: results/<このファイル名>.tsv（走行 × 保存歩 × 1 行）と .txt（要約）
使い方: python3 このファイル   （走行の途中でも、保存済みの歩だけ読む）
"""
import importlib.util
import pathlib
import sys

import mpmath

sys.set_int_max_str_digits(0)
sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
_spec = importlib.util.spec_from_file_location(
    "readout_1218",
    HERE / "readout_n64_base_point_state_with_the_2x2x2_array_changed_in_one_block_only_magnitudes_by_block_class_and_invariants_20261218.py")
R = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(R)

RUNS_ROOT = HERE / "unified_engine_v2" / "bigexp_v0_4_sparse_seed_every_step" / "runs"
NEW = RUNS_ROOT / "n64_base_point_state_with_three_neighbours_of_one_cell_times_1_plus_eps_different_or_equal_along_i_j_k_20261219"
OLD = RUNS_ROOT / "n64_base_point_state_with_the_2x2x2_array_changed_in_one_block_only_20261218"
RUNS = [
    NEW / "different_eps_i_1over16__j_1over32__k_1over64",
    NEW / "equal_eps_1over16_on_i_j_k",
    OLD / "block_000_one_cell_606_times_1_plus_1over16",
]
OUT = HERE / "results" / pathlib.Path(__file__).stem
TXT_TAUS = (0, 1, 2, 3, 4, 5, 10, 20, 40, 60, 100, 200, 400, 1000, 2000, 3000, 4000, 5000)


def lg12(x):
    return "-inf" if x == 0 else "%.12f" % float(mpmath.log(x, 2))


def classes_12_digits(cells):
    mags = {idx: abs(v) for idx, v in cells.items()}
    gmax = max(mags.values())
    by = {c: [] for c in R.CLASSES}
    for idx, a in mags.items():
        by[R.block_class(idx)].append(a)
    row, top = {}, {}
    for c in R.CLASSES:
        v = by[c]
        row[f"{c}_log2_max_12"] = lg12(max(v) / gmax) if v else "none"
        row[f"{c}_log2_min_12"] = lg12(min(v) / gmax) if v else "none"
        top[c] = max(v) if v else None
    for a, b in (("I", "K"), ("I", "J"), ("J", "K")):
        row[f"log2_max_{a}_minus_log2_max_{b}"] = "%.12f" % float(mpmath.log(top[a] / top[b], 2))
    return row


def main():
    rows, txt = [], []
    for d in RUNS:
        states = sorted((d / "states").glob("state_tau_*.tri2")) if (d / "states").exists() else []
        if not states:
            txt.append(f"== {d.name}  no saved state on this machine")
            continue
        txt.append(f"== {d.name}  saved states read: {len(states)}  last tau: {int(states[-1].stem.split('_')[-1])}")
        for p in states:
            tau = int(p.stem.split("_")[-1])
            cells = R.read_state(p)
            row = {"run": d.name, "tau": tau}
            row.update(R.one_state(cells, tau))
            row.update(classes_12_digits(cells))
            rows.append(row)
            if tau in TXT_TAUS:
                txt.append("  tau %5d nz %5d bg-sign %d | I %s..%s | J %s..%s | K %s..%s | I-K %s  I-J %s  J-K %s | IJ %s..%s | IK %s..%s | JK %s..%s | IJK %s..%s | none %s..%s | I1/S2 %s I2/S2 %s" % (
                    tau, row["nz"], row["cells_with_background_sign"],
                    row["I_log2_max_12"], row["I_log2_min_12"], row["J_log2_max_12"], row["J_log2_min_12"],
                    row["K_log2_max_12"], row["K_log2_min_12"],
                    row["log2_max_I_minus_log2_max_K"], row["log2_max_I_minus_log2_max_J"], row["log2_max_J_minus_log2_max_K"],
                    row["IJ_log2_max_12"], row["IJ_log2_min_12"], row["IK_log2_max_12"], row["IK_log2_min_12"],
                    row["JK_log2_max_12"], row["JK_log2_min_12"], row["IJK_log2_max_12"], row["IJK_log2_min_12"],
                    row["none_log2_max_12"], row["none_log2_min_12"], row["I1_over_S2"], row["I2_over_S2"]))
        print(txt[-1], flush=True)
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
