#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""N = 8: the completely packed 8x8x8 (reference run of 12/18) with the THREE neighbours of the cell (0,0,0)
multiplied by (1 + eps), eps different along i, j, k (main run) or equal (control).  2026-12-19

Kihara-san (12/19): "IJK方向にことなる種を置いてみますか？" ... "さきにN=８のギチギチだけやってみますか？"
Question: can the three indices be told apart?  In the runs of 12/18 with the ONE cell (0,0,0) times (1 + eps) the
displacement of the class (i other) equals that of the class (k other), and (j other) differs: Tri commutes with the
exchange of the first and third index, so a change that treats i and k alike cannot separate them.
Reference: run_n8_all_64_positions_of_the_8x8x8_filled_with_the_stable_2x2x2_array_to_100_steps_20261218.py
  T[2a+x][2b+y][2c+z] = array1[4x+2y+z], array 1 = (+1,+1,+1,-1,-1,-1,+1,-1), all 512 cells nonzero.
Change (exact fractions, no random numbers), once in the initial value; the sign of each cell is kept:
    neighbour along i: cell (1,0,0), value -1      neighbour along j: cell (0,1,0), value +1
    neighbour along k: cell (0,0,1), value +1
  different_eps_i_1over16__j_1over32__k_1over64 : eps = 1/16, 1/32, 1/64 along i, j, k   (main run)
  equal_eps_1over16_on_i_j_k                   : eps = 1/16 on all three                (control)
  (the same two changes as the N = 64 base-point runs of the same day)
Conditions: same as the reference (engine v0_4 without --seed-all-every-step, 512 bit, every step 0..100 saved).
No division, no normalization.
Usage: python3 <this file> [steps=100]
Output: runs/n8_all_64_positions_filled_and_three_neighbours_of_cell_000_times_1_plus_eps_different_or_equal_along_i_j_k_to_100_steps_20261219/
"""
import json
import sys
from fractions import Fraction

sys.dont_write_bytecode = True
import check_n8_v0_4_vs_v0_3_stepwise_runs_20261215 as C  # noqa: E402
sys.path.insert(0, str(C.HERE.parent))
import tri_engine_io as IO  # noqa: E402

ARRAY1 = (1, 1, 1, -1, -1, -1, 1, -1)
R2, R4 = range(2), range(4)
NEIGHBOURS = {"i": (1, 0, 0), "j": (0, 1, 0), "k": (0, 0, 1)}
EXPECT = {"i": -1, "j": 1, "k": 1}
RUNS = {
    "different_eps_i_1over16__j_1over32__k_1over64": {"i": Fraction(1, 16), "j": Fraction(1, 32), "k": Fraction(1, 64)},
    "equal_eps_1over16_on_i_j_k": {"i": Fraction(1, 16), "j": Fraction(1, 16), "k": Fraction(1, 16)},
}


def main():
    steps = int(sys.argv[1]) if len(sys.argv) > 1 else 100
    out = C.HERE / "runs" / "n8_all_64_positions_filled_and_three_neighbours_of_cell_000_times_1_plus_eps_different_or_equal_along_i_j_k_to_100_steps_20261219"
    if out.exists():
        raise SystemExit(f"{out} already exists. Move it away before running again.")
    (out / "init").mkdir(parents=True)
    C.OUT = out
    C.THREADS = 1
    runs = []
    for name, eps in RUNS.items():
        cells = {(2 * a + x, 2 * b + y, 2 * c + z): ARRAY1[4 * x + 2 * y + z]
                 for a in R4 for b in R4 for c in R4 for x in R2 for y in R2 for z in R2}
        assert len(cells) == 512
        for axis, cell in NEIGHBOURS.items():
            assert cells[cell] == EXPECT[axis]
            cells[cell] = cells[cell] * (1 + eps[axis])
        init = out / "init" / f"{name}.tri"
        IO.write_tri_state_dec(str(init), 8, cells, prec_bits=C.PREC)
        d, rc, el = C.engine(name, ["--init-file", str(init), "--steps", str(steps),
                                    "--save-steps", ",".join(map(str, range(steps + 1)))])
        runs.append({"name": name, "eps": {a: str(e) for a, e in eps.items()}, "cells": {a: list(c) for a, c in NEIGHBOURS.items()},
                     "values": {a: str(cells[c]) for a, c in NEIGHBOURS.items()},
                     "rc": rc, "elapsed_sec": el, "init_file_sha256": C.sha256(init)})
        print(name, "rc", rc, el, "s", flush=True)
    (out / "summary.json").write_text(json.dumps(
        {"engine_sha256": C.sha256(C.ENGINE), "prec_bits": C.PREC, "steps": steps, "array": list(ARRAY1), "runs": runs}, indent=1), encoding="utf-8")


if __name__ == "__main__":
    main()
