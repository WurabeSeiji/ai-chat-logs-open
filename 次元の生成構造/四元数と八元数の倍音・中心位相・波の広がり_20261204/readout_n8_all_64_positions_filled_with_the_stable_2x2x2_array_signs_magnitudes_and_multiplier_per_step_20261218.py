#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""読出し：N = 8 で 8×8×8 を安定な 2×2×2 の配列でびっちり詰めた走行（64 か所、512 マス、100 歩、512 ビット）。2026-12-18

走行: unified_engine_v2/bigexp_v0_4_sparse_seed_every_step/
  run_n8_all_64_positions_of_the_8x8x8_filled_with_the_stable_2x2x2_array_to_100_steps_20261218.py
読むもの（0〜100 の全ての歩）:
  - 0 でないマスの数、マスの大きさの種類の数（仮数部と 2 のべきをそのまま比べる。丸めなし）。
  - 64 個の 2×2×2 のかたまりの符号の並びが、安定な配列 8 個のどれか（番号）の度数。
  - 歩ごとの倍率は読んでいない。状態ファイルのマスの値は共通の目盛り（エンジンが別に持つ指数 E）を外した値なので、
    ファイルのマスの値だけからは 1 歩の倍率は出ない。倍率 256 は手計算（Tri(全マス 1 の 4×4×4) = 64 倍、配列 1 が 4 倍）による。
出力: results/<このファイル名>.tsv と .txt
使い方: python3 このファイル
"""
import collections
import pathlib
import sys

import mpmath

sys.set_int_max_str_digits(0)
sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
ENG = HERE / "unified_engine_v2" / "bigexp_v0_4_sparse_seed_every_step"
sys.path.insert(0, str(HERE / "unified_engine_v2" / "bigexp_v0_1"))
sys.path.insert(0, str(ENG))
import tri_bigexp_io as tbio  # noqa: E402
import run_n8_period_2_sign_arrays_placed_on_the_8_cells_of_the_degenerate_states_no_seed_to_40000_20261216 as S16  # noqa: E402

mpmath.mp.prec = 1024
STABLE = {s: n + 1 for n, s in enumerate(S16.stable_period_2_arrays())}
RUN = ENG / "runs" / "n8_all_64_positions_filled_with_the_stable_2x2x2_array_to_100_steps_20261218" / "all_64_positions"
OUT = HERE / "results" / pathlib.Path(__file__).stem


def main():
    rows = []
    for p in sorted((RUN / "states").glob("state_tau_*.tri2")):
        tau = int(p.stem.split("_")[-1])
        st = tbio.load_bigexp_state_mpmath(str(p), prec_bits=1024)
        ent = {idx: (m, e) for idx, (m, e) in st["entries"].items() if m != 0}
        emax = max(e for _, e in ent.values())
        mags = {mpmath.nstr(abs(mpmath.ldexp(m, e - emax)), 150) for m, e in ent.values()}
        kinds = collections.Counter()
        for a in range(4):
            for b in range(4):
                for c in range(4):
                    s = tuple(1 if ent.get((2 * a + x, 2 * b + y, 2 * c + z), (0, 0))[0] > 0 else -1
                              for x in range(2) for y in range(2) for z in range(2))
                    kinds[STABLE.get(s, "other")] += 1
        rows.append((tau, len(ent), len(mags), " ".join(f"{k}:{v}" for k, v in sorted(kinds.items(), key=str))))
    OUT.parent.mkdir(exist_ok=True)
    with open(str(OUT) + ".tsv", "w", encoding="utf-8") as f:
        f.write("tau\tnonzero_cells\tdistinct_magnitudes_150_digits\tstable_array_number_of_the_64_blocks\n")
        for r in rows:
            f.write("\t".join(str(x) for x in r) + "\n")
    summ = collections.Counter((r[1], r[2], r[3], r[0] % 2) for r in rows if r[0] > 0)
    txt = ["tau = 0: " + str(rows[0][1:4])] + [f"tau 1..100, (nonzero cells, distinct magnitudes, arrays of the 64 blocks, tau mod 2) : number of steps"]
    txt += [f"  {k} : {v}" for k, v in sorted(summ.items(), key=str)]
    pathlib.Path(str(OUT) + ".txt").write_text("\n".join(txt) + "\n", encoding="utf-8")
    print("\n".join(txt))


if __name__ == "__main__":
    main()
