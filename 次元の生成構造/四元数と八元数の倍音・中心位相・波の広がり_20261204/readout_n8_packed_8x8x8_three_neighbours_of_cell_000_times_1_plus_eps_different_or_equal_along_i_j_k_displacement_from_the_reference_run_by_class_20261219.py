#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""読出し：びっちり詰めた 8×8×8 で、マス (0,0,0) の i・j・k の隣 3 マスを (1+ε) 倍にした走行の、基準の走行からの変位（類ごと・全歩）。2026-12-19

走行: unified_engine_v2/bigexp_v0_4_sparse_seed_every_step/
  基準  run_n8_all_64_positions_of_the_8x8x8_filled_with_the_stable_2x2x2_array_to_100_steps_20261218.py
  変更  run_n8_all_64_positions_filled_with_the_stable_2x2x2_array_and_the_three_neighbours_of_cell_000_times_1_plus_eps_different_or_equal_along_i_j_k_to_100_steps_20261219.py
        different_eps_i_1over16__j_1over32__k_1over64（本番）、equal_eps_1over16_on_i_j_k（対照）
  比較：12/18 の「マス (0,0,0) だけ (1+1/16) 倍」の走行も同じ関数で読む。
変位の定義とマスの類は 12/18 の読出し
  readout_n8_packed_8x8x8_cell_000_times_1_plus_eps_displacement_of_every_cell_from_the_reference_run_at_every_step_and_frames_for_the_viewer_20261218.py
  と同じ（その load と cls をそのまま使う）。物差しのマス (7,7,7)、
      u_c(τ) = [x_c / x_r]（変更した走行） ÷ [x_c / x_r]（基準の走行） − 1
  類：各添字について s（値 0）、p（値 1）、o（2〜7）。割り算はこの読出しの中だけで、走行には入っていない。乱数は使わない。
問い：i だけ別の値のマス（類 o,s,s）、j だけ（s,o,s）、k だけ（s,s,o）の変位が 3 つとも違う値になるか。
出力:
  results/<このファイル名>.tsv : 走行 × 歩 × 27 類ごとの、マスの数、u の最大・最小（20 桁）、|u| の最大、u の種類の数（40 桁）
  results/<このファイル名>.txt : 要約（1 本の添字だけが o の 3 類、1 本だけが p の 3 類、2 本が o の 3 類の |u| の最大を 12 桁）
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
    "readout_1218",
    HERE / "readout_n8_packed_8x8x8_cell_000_times_1_plus_eps_displacement_of_every_cell_from_the_reference_run_at_every_step_and_frames_for_the_viewer_20261218.py")
Q = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(Q)

NEW = Q.RUNS_DIR / "n8_all_64_positions_filled_and_three_neighbours_of_cell_000_times_1_plus_eps_different_or_equal_along_i_j_k_to_100_steps_20261219"
RUNS = [NEW / "different_eps_i_1over16__j_1over32__k_1over64", NEW / "equal_eps_1over16_on_i_j_k",
        Q.CH / "cell_000_times_1_plus_1over16"]
OUT = HERE / "results" / pathlib.Path(__file__).stem
TXT_TAUS = (0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 20, 21, 50, 51, 99, 100)
GROUPS = [("one index other", ["i:o j:s k:s", "i:s j:o k:s", "i:s j:s k:o"]),
          ("one index partner", ["i:p j:s k:s", "i:s j:p k:s", "i:s j:s k:p"]),
          ("two indices other", ["i:s j:o k:o", "i:o j:s k:o", "i:o j:o k:s"])]


def main():
    rows, txt = [], []
    for d in RUNS:
        txt.append(f"== {d.name}")
        for tau in range(101):
            ref, _, _ = Q.load(Q.REF / f"state_tau_{tau:06d}.tri2")
            ch, _, _ = Q.load(d / "states" / f"state_tau_{tau:06d}.tri2")
            assert set(ref) == set(ch) and len(ref) == 512
            u = {idx: ch[idx] / ref[idx] - 1 for idx in ref}
            by = collections.defaultdict(list)
            for idx, v in u.items():
                by[Q.cls(idx)].append(v)
            amax = {}
            for c in sorted(by):
                v = by[c]
                amax[c] = max(abs(x) for x in v)
                rows.append((d.name, tau, c, len(v), mpmath.nstr(max(v), 20), mpmath.nstr(min(v), 20),
                             mpmath.nstr(amax[c], 20), len({mpmath.nstr(x, 40) for x in v})))
            if tau in TXT_TAUS:
                nzc = sum(1 for v in u.values() if v != 0)
                txt.append("  tau %3d  cells with u != 0: %3d | " % (tau, nzc) + " | ".join(
                    name + ": " + "  ".join(f"{c.replace(' ', '')} {mpmath.nstr(amax[c], 12)}" for c in cs) for name, cs in GROUPS))
        print(d.name, "done", flush=True)
    OUT.parent.mkdir(exist_ok=True)
    with open(str(OUT) + ".tsv", "w", encoding="utf-8") as f:
        f.write("run\ttau\tclass\tcells\tu_max\tu_min\tabs_u_max\tdistinct_u_40_digits\n")
        for r in rows:
            f.write("\t".join(str(x) for x in r) + "\n")
    pathlib.Path(str(OUT) + ".txt").write_text("\n".join(txt) + "\n", encoding="utf-8")
    print("\n".join(txt))


if __name__ == "__main__":
    main()
