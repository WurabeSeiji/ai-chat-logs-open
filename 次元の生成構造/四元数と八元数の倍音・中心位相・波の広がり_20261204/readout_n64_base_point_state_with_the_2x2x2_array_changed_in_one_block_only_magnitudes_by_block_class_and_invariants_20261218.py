#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""読出し：N = 64 の基点の状態で、1 区画だけ 2×2×2 の値を変えた走行（10 本、5000 歩、512 ビット）。2026-12-18

走行: unified_engine_v2/bigexp_v0_4_sparse_seed_every_step/
  run_n64_base_point_state_with_the_2x2x2_array_changed_in_one_block_only_other_stable_array_or_one_cell_times_1_plus_eps_20261218.py
  背景は全 512 区画に安定な周期 2 の配列 1（位置 ik_67__j_01）。区画 (0,0,0) だけ、A：別の安定な配列 2〜8 に置き換え、
  B：1 マス (6,0,6) を (1+ε) 倍（ε = 1/16、1/1024、1/640000）。変更は初期値の 1 回だけ。
読むもの（保存した歩ごと。状態ファイルの仮数部と 2 のべきを mpmath で読む。倍精度に直すのは最後に対数を書くときだけ）:
  - 0 でないマスの数、出発点の 4096 マスと同じ位置か。
  - マスの大きさの広がり: log2(最小/最大)（0 でないマスの全体）。
  - 区画を、変えた区画 (0,0,0) と区画の番号を共有する添字で 8 つの類に分ける
      IJK（変えた区画そのもの）、IJ・IK・JK（2 本共有）、I・J・K（1 本共有）、none（共有なし）。
    類ごとに、マスの大きさの最大と最小を全体の最大に対する log2 で書き、類の中の異なる大きさの数（60 桁で比べる）を書く。
    区画の番号は場所ではない。ここでの類は「変えた区画と同じ番号を何本持つか」で、遠近ではない。
  - 符号: 背景の符号（偶数歩は配列 1、奇数歩は Tri(配列 1)）と同じマスの数（全体、変えた区画を除く）。
  - 読み方によらない 2 次の量 I1 = Σ_p tr(M_p M_p)、I2 = Σ_p (tr M_p)²（M_p[i][q] = T[i][p][q]）を、二乗和 S2 で割った値。
    割り算はこの読出しの中だけで、走行には入っていない。乱数は使わない。
出力: results/<このファイル名>.tsv（走行 × 保存歩 × 1 行）と .txt（要約）
使い方: python3 このファイル
"""
import json
import pathlib
import sys

import mpmath

sys.set_int_max_str_digits(0)
sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE / "unified_engine_v2" / "bigexp_v0_1"))
import tri_bigexp_io as tbio  # noqa: E402

PREC_READ = 1024
mpmath.mp.prec = PREC_READ
RUNS = (HERE / "unified_engine_v2" / "bigexp_v0_4_sparse_seed_every_step" / "runs"
        / "n64_base_point_state_with_the_2x2x2_array_changed_in_one_block_only_20261218")
OUT = HERE / "results" / pathlib.Path(__file__).stem
P = (6, 7)
ARRAY1 = (1, 1, 1, -1, -1, -1, 1, -1)
R2, R8 = range(2), range(8)
CLASSES = ["IJK", "IJ", "IK", "JK", "I", "J", "K", "none"]


def tri2(T):
    return [[[sum(T[i][p][q] * T[q][j][r] * T[r][p][k] for p in R2 for q in R2 for r in R2)
              for k in R2] for j in R2] for i in R2]


T0 = [[[ARRAY1[4 * a + 2 * b + c] for c in R2] for b in R2] for a in R2]
T1 = tri2(T0)
WANT = [{(8 * I + P[a], 8 * J + b, 8 * K + P[c]): (1 if T[a][b][c] > 0 else -1)
         for I in R8 for J in R8 for K in R8 for a in R2 for b in R2 for c in R2} for T in (T0, T1)]


def block_class(idx):
    i, j, k = idx
    s = ("I" if i // 8 == 0 else "") + ("J" if j // 8 == 0 else "") + ("K" if k // 8 == 0 else "")
    return s or "none"


def lg(x):
    return "-inf" if x == 0 else "%.6f" % float(mpmath.log(x, 2))


def read_state(path):
    st = tbio.load_bigexp_state_mpmath(str(path), prec_bits=PREC_READ)
    ent = [(idx, m, e) for idx, (m, e) in st["entries"].items() if m != 0]
    emax = max(e for _, _, e in ent)
    return {idx: mpmath.ldexp(m, e - emax) for idx, m, e in ent}   # 2 のべきで単位をそろえるだけ（読出しの中）


def one_state(cells, tau):
    mags = {idx: abs(v) for idx, v in cells.items()}
    gmax, gmin = max(mags.values()), min(mags.values())
    row = {"nz": len(cells), "on_the_4096_start_cells": int(set(cells) == set(WANT[0])),
           "log2_min_over_max_all_cells": lg(gmin / gmax)}
    want = WANT[tau % 2]
    same = [idx for idx, v in cells.items() if idx in want and (v > 0) == (want[idx] > 0)]
    row["cells_with_background_sign"] = len(same)
    row["cells_with_background_sign_outside_block_000"] = sum(1 for idx in same if block_class(idx) != "IJK")
    by = {c: [] for c in CLASSES}
    for idx, a in mags.items():
        by[block_class(idx)].append(a)
    for c in CLASSES:
        v = by[c]
        row[f"{c}_cells"] = len(v)
        row[f"{c}_log2_max_over_global_max"] = lg(max(v) / gmax) if v else "none"
        row[f"{c}_log2_min_over_global_max"] = lg(min(v) / gmax) if v else "none"
        row[f"{c}_distinct_magnitudes_60_digits"] = len({mpmath.nstr(x / gmax, 60) for x in v})
    S2 = mpmath.fsum(v * v for v in cells.values())
    I1 = mpmath.fsum(v * cells[(q, p, i)] for (i, p, q), v in cells.items() if (q, p, i) in cells)
    tr = {}
    for (i, p, q), v in cells.items():
        if i == q:
            tr[p] = tr.get(p, mpmath.mpf(0)) + v
    I2 = mpmath.fsum(t * t for t in tr.values())
    row["I1_over_S2"] = mpmath.nstr(I1 / S2, 15)
    row["I2_over_S2"] = mpmath.nstr(I2 / S2, 15)
    return row


def main():
    summ = json.loads((RUNS / "summary.json").read_text(encoding="utf-8"))
    rows, txt = [], []
    for r in summ["runs"]:
        d = RUNS / r["name"]
        traj = {}
        with open(d / "trajectory.tsv", encoding="utf-8") as f:
            head = f.readline().rstrip("\n").split("\t")
            for ln in f:
                t = dict(zip(head, ln.rstrip("\n").split("\t")))
                traj[int(t["tau"])] = t
        nz_all = [int(t["nz"]) for t in traj.values()]
        txt.append(f"== {r['name']}  (rc={r['rc']}, {r['elapsed_sec']} s)  nz over all {len(nz_all)} steps: min {min(nz_all)} max {max(nz_all)}")
        for p in sorted((d / "states").glob("state_tau_*.tri2")):
            tau = int(p.stem.split("_")[-1])
            row = {"run": r["name"], "tau": tau}
            row.update(one_state(read_state(p), tau))
            rows.append(row)
            if tau in (0, 1, 2, 10, 20, 40, 60, 100, 200, 400, 1000, 2000, 5000):
                txt.append("  tau %5d nz %5d spread %s | IJK max %s min %s | IJ %s %s | IK %s %s | JK %s %s | I %s | J %s | K %s | none %s %s | bg-sign %d (outside %d of 4088) | I1/S2 %s I2/S2 %s" % (
                    tau, row["nz"], row["log2_min_over_max_all_cells"],
                    row["IJK_log2_max_over_global_max"], row["IJK_log2_min_over_global_max"],
                    row["IJ_log2_max_over_global_max"], row["IJ_log2_min_over_global_max"],
                    row["IK_log2_max_over_global_max"], row["IK_log2_min_over_global_max"],
                    row["JK_log2_max_over_global_max"], row["JK_log2_min_over_global_max"],
                    row["I_log2_max_over_global_max"], row["J_log2_max_over_global_max"], row["K_log2_max_over_global_max"],
                    row["none_log2_max_over_global_max"], row["none_log2_min_over_global_max"],
                    row["cells_with_background_sign"], row["cells_with_background_sign_outside_block_000"],
                    row["I1_over_S2"], row["I2_over_S2"]))
        print(txt[-1] if txt else "", flush=True)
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
