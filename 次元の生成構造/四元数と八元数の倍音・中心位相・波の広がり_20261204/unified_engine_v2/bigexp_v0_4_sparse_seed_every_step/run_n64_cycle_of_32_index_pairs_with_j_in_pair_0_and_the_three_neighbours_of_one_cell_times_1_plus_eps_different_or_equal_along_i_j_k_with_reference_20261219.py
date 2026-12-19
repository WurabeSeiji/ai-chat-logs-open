#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""N = 64: the cycle of 32 index pairs (j in pair 0) of 12/18, with the THREE neighbours of one cell multiplied by
(1 + eps), eps different along i, j, k (main run) or equal (control), and the unchanged state again (reference).  2026-12-19

Kihara-san (12/19): the packed state swings with no phase lag from pair to pair (a standing wave), so the winding cannot
be read; a state in which the pairs have an order is needed.  Instruction: "実行してください".
State of 12/18 (run_n64_2x2x2_stable_arrays_on_32_index_pairs_diagonal_swap_3_cycle_and_32_cycle_placements_20261218.py,
placement cycle_of_32__j_in_pair_0; its cells_for is used as it is): for a = 0..31 the array 1 = (+1,+1,+1,-1,-1,-1,+1,-1) on
    i in pair a,  j in pair 0,  k in pair a+1 (mod 32)        (256 cells)
In that run the difference (pair of k) - (pair of i) is multiplied by 3 at every step (1, 3, 9, 27, 17, ...; back after 8 steps).
Change (exact fractions, no random numbers), once in the initial value, signs kept; the cell is the corner (0,0,2) of the array a = 0:
    neighbour along i: cell (1,0,2), value -1      neighbour along j: cell (0,1,2), value +1
    neighbour along k: cell (0,0,3), value +1
  reference_no_change                           : the state of 12/18 unchanged (the init file must be identical; checked by sha256)
  different_eps_i_1over16__j_1over32__k_1over64 : eps = 1/16, 1/32, 1/64 along i, j, k   (main run)
  equal_eps_1over16_on_i_j_k                    : eps = 1/16 on all three                (control)
Conditions: engine v0_4 without --seed-all-every-step, 512 bit, 1 thread.  Saved steps: every step 0..200 and the saved
steps of the run of 12/18.  No division, no normalization.
Usage: python3 <this file> [steps=5000]
Output: runs/n64_cycle_of_32_index_pairs_j_in_pair_0_three_neighbours_of_one_cell_times_1_plus_eps_different_or_equal_along_i_j_k_with_reference_20261219/
"""
import importlib.util
import json
import sys
from fractions import Fraction

sys.dont_write_bytecode = True
import check_n8_v0_4_vs_v0_3_stepwise_runs_20261215 as C  # noqa: E402
sys.path.insert(0, str(C.HERE.parent))
import tri_engine_io as IO  # noqa: E402

_spec = importlib.util.spec_from_file_location("placements_1218", C.HERE / "run_n64_2x2x2_stable_arrays_on_32_index_pairs_diagonal_swap_3_cycle_and_32_cycle_placements_20261218.py")
M = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(M)

PLACE = "cycle_of_32__j_in_pair_0"
OLD_INIT = C.HERE / "runs" / "n64_2x2x2_stable_arrays_on_32_index_pairs_3_cycle_and_32_cycle_with_j_common_inside_a_cycle_20261218" / "init" / f"{PLACE}.tri"
NEIGHBOURS = {"i": (1, 0, 2), "j": (0, 1, 2), "k": (0, 0, 3)}
EXPECT = {"i": -1, "j": 1, "k": 1}
RUNS = {
    "reference_no_change": {},
    "different_eps_i_1over16__j_1over32__k_1over64": {"i": Fraction(1, 16), "j": Fraction(1, 32), "k": Fraction(1, 64)},
    "equal_eps_1over16_on_i_j_k": {"i": Fraction(1, 16), "j": Fraction(1, 16), "k": Fraction(1, 16)},
}


def main():
    steps = int(sys.argv[1]) if len(sys.argv) > 1 else 5000
    out = C.HERE / "runs" / "n64_cycle_of_32_index_pairs_j_in_pair_0_three_neighbours_of_one_cell_times_1_plus_eps_different_or_equal_along_i_j_k_with_reference_20261219"
    if out.exists():
        raise SystemExit(f"{out} already exists. Move it away before running again.")
    (out / "init").mkdir(parents=True)
    C.OUT = out
    C.THREADS = 1
    save = [x for x in sorted(set(C.SAVE1) | set(C.SAVE2) | set(range(201))) if x <= steps]
    runs = []
    for name, eps in RUNS.items():
        cells = M.cells_for(PLACE)
        for axis, e in eps.items():
            cell = NEIGHBOURS[axis]
            assert cells[cell] == EXPECT[axis]
            cells[cell] = cells[cell] * (1 + e)
        init = out / "init" / f"{name}.tri"
        IO.write_tri_state_dec(str(init), 64, cells, prec_bits=C.PREC)
        if not eps:
            assert C.sha256(init) == C.sha256(OLD_INIT), "the reference init file differs from the one of 12/18"
        d, rc, el = C.engine(name, ["--init-file", str(init), "--steps", str(steps), "--save-steps", ",".join(map(str, save))])
        runs.append({"name": name, "eps": {a: str(e) for a, e in eps.items()}, "cells": {a: list(NEIGHBOURS[a]) for a in eps},
                     "values": {a: str(cells[NEIGHBOURS[a]]) for a in eps}, "rc": rc, "elapsed_sec": el, "init_file_sha256": C.sha256(init)})
        print(name, "rc", rc, el, "s", flush=True)
    (out / "summary.json").write_text(json.dumps(
        {"engine_sha256": C.sha256(C.ENGINE), "prec_bits": C.PREC, "threads_per_run": 1, "steps": steps, "saved_steps": save,
         "array": list(M.ARRAY1), "placement": PLACE, "runs": runs}, indent=1), encoding="utf-8")


if __name__ == "__main__":
    main()
