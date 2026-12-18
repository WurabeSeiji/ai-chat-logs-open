#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""読出し：N = 64 の基点の状態で、区画 (0,0,0) に 4×4×4 の周期 2 の符号配列を置いた走行（5 本、512 ビット）。2026-12-18

走行: unified_engine_v2/bigexp_v0_4_sparse_seed_every_step/
  run_n64_base_point_state_with_a_4x4x4_period_2_sign_array_placed_in_one_block_only_20261218.py
  背景は全 512 区画に安定な周期 2 の配列 1（位置 ik_67__j_01）。区画 (0,0,0) の i,k ∈ {4..7}、j ∈ {0..3} に 4×4×4 を置く。
  そのうち {6,7}×{0,1}×{6,7} の 8 マスは背景と同じ値なので、初期値での変更は増やした 56 マス。変更は初期値の 1 回だけ。
読むもの：マスを 4 つの組に分ける（組ごとの量は、12/18 の「空にする・位置を動かす」の読出しと同じ関数で計算する）。
    bg     : 背景のマスのうち区画 (0,0,0) 以外の 4088 マス
    bg000  : 区画 (0,0,0) の背景の 8 マス（4×4×4 の一部でもある）
    placed : 初期値で増やした 56 マス
    born   : それ以外のマス（走行の中で 0 でなくなったマス）
  組ごとに、0 でないマスの数、大きさの最大と最小（全体の最大に対する log2）、異なる大きさの数（60 桁で比べる）。
  bg は、区画 (0,0,0) と区画の番号を共有する添字の数（2・1・0 本）でも分ける。区画の番号は場所ではない。
  読み方によらない 2 次の量 I1 = Σ_p tr(M_p M_p)、I2 = Σ_p (tr M_p)² を二乗和 S2 で割った値。
  割り算はこの読出しの中だけで、走行には入っていない。乱数は使わない。
出力: results/<このファイル名>.tsv（走行 × 保存歩 × 1 行）と .txt（要約）
使い方: python3 このファイル
"""
import importlib.util
import pathlib
import sys

sys.set_int_max_str_digits(0)
sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
_spec = importlib.util.spec_from_file_location(
    "readout_emptied_or_moved",
    HERE / "readout_n64_base_point_state_with_block_000_emptied_or_array_moved_background_cells_moved_cells_and_newly_born_cells_read_separately_20261218.py")
Q = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(Q)          # one_state、BG、BG000、R.read_state を使う

RUNS = HERE / "unified_engine_v2" / "bigexp_v0_4_sparse_seed_every_step" / "runs" / "n64_base_point_state_with_a_4x4x4_period_2_sign_array_placed_in_one_block_only_20261218"
OUT = HERE / "results" / pathlib.Path(__file__).stem
PLACED = {(i, j, k) for i in range(4, 8) for j in range(0, 4) for k in range(4, 8)} - Q.BG000
assert len(PLACED) == 56
TXT_TAUS = (0, 1, 2, 3, 4, 5, 6, 8, 10, 20, 30, 50, 100, 200, 400, 1000, 2000, 3000, 4000, 5000)


def main():
    rows, txt = [], []
    for d in sorted(p for p in RUNS.iterdir() if p.name.startswith("block_000_4x4x4__")):
        states = sorted((d / "states").glob("state_tau_*.tri2"))
        txt.append(f"== {d.name}  saved states read: {len(states)}  last tau: {int(states[-1].stem.split('_')[-1])}")
        kind = None
        for p in states:
            tau = int(p.stem.split("_")[-1])
            row = {"run": d.name, "tau": tau}
            r, kind = Q.one_state(Q.R.read_state(p), PLACED)
            row.update(r)
            rows.append(row)
            if tau in TXT_TAUS or p == states[-1]:
                txt.append("  tau %5d nz %5d | bg %d max %s min %s (share2 min %s, share1 min %s, share0 min %s) | bg000 %d %s..%s | placed %d %s..%s kinds %d | born %d %s..%s kinds %d | I1/S2 %s I2/S2 %s" % (
                    tau, row["nz"], row["bg_cells"], row["bg_log2_max_over_global_max"], row["bg_log2_min_over_global_max"],
                    row["bg_sharing_2_block_numbers_log2_min_over_global_max"], row["bg_sharing_1_block_numbers_log2_min_over_global_max"],
                    row["bg_sharing_0_block_numbers_log2_min_over_global_max"],
                    row["bg000_cells"], row["bg000_log2_max_over_global_max"], row["bg000_log2_min_over_global_max"],
                    row["placed_cells"], row["placed_log2_max_over_global_max"], row["placed_log2_min_over_global_max"], row["placed_distinct_magnitudes_60_digits"],
                    row["born_cells"], row["born_log2_max_over_global_max"], row["born_log2_min_over_global_max"],
                    row["born_distinct_magnitudes_60_digits"], row["I1_over_S2"], row["I2_over_S2"]))
        txt.append("  born cells at the last saved state, by inner position (i mod 8, j mod 8, k mod 8) and block class: %d kinds (inner position, class); cells per class:" % len(kind))
        per_class = {}
        for (inner, cls), n in kind.items():
            per_class[cls] = per_class.get(cls, 0) + n
        txt.append("    " + ", ".join(f"{c}: {n}" for c, n in sorted(per_class.items())))
        print(d.name, len(states), flush=True)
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
