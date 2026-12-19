#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""N = 8: the completely packed 8x8x8 with the THREE neighbours of the cell (0,0,0) times (1 - eps): the seeds of the
long runs of the same day with the sign of eps reversed.  Long run to 40000 steps.  2026-12-19

Kihara-san (12/19): the three seeds look like a velocity vector, not a distance.  "確かめてください"
Question: the slow flow dA/ds = J Q(A) is a homogeneous quadratic equation, so if A(s) is a solution, -A(-s) is one too.
A seed with the opposite sign should then follow the same path backwards.  Runs:
  equal_minus_eps_1over16_on_i_j_k                         : (1 - 1/16) on all three neighbours
  different_minus_eps_i_1over16__j_1over32__k_1over64      : (1 - 1/16), (1 - 1/32), (1 - 1/64) along i, j, k
Everything else (state, cells, conditions, saved steps) is that of
  run_n8_all_64_positions_filled_with_the_stable_2x2x2_array_reference_and_three_neighbours_of_cell_000_times_1_plus_eps_different_or_equal_along_i_j_k_long_run_to_40000_steps_20261219.py
whose reference run is used for the readout.  Exact fractions, no random numbers, no division, no normalization.
Usage: python3 <this file> [steps=40000]
Output: runs/n8_all_64_positions_filled_and_three_neighbours_of_cell_000_times_1_minus_eps_equal_and_different_long_run_to_40000_steps_20261219/
"""
import concurrent.futures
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
RUNS = {"equal_minus_eps_1over16_on_i_j_k": {"i": Fraction(-1, 16), "j": Fraction(-1, 16), "k": Fraction(-1, 16)},
        "different_minus_eps_i_1over16__j_1over32__k_1over64": {"i": Fraction(-1, 16), "j": Fraction(-1, 32), "k": Fraction(-1, 64)}}


def main():
    steps = int(sys.argv[1]) if len(sys.argv) > 1 else 40000
    out = C.HERE / "runs" / "n8_all_64_positions_filled_and_three_neighbours_of_cell_000_times_1_minus_eps_equal_and_different_long_run_to_40000_steps_20261219"
    if out.exists():
        raise SystemExit(f"{out} already exists. Move it away before running again.")
    (out / "init").mkdir(parents=True)
    C.OUT = out
    C.THREADS = 1
    save = [t for t in sorted(set(range(201)) | {t for t in range(steps + 1) if t % 20 in (0, 1)} | {steps}) if t <= steps]
    inits = {}
    for name, e in RUNS.items():
        cells = {(2 * a + x, 2 * b + y, 2 * c + z): ARRAY1[4 * x + 2 * y + z]
                 for a in R4 for b in R4 for c in R4 for x in R2 for y in R2 for z in R2}
        for axis, cell in NEIGHBOURS.items():
            assert cells[cell] == EXPECT[axis]
            cells[cell] = cells[cell] * (1 + e[axis])
        inits[name] = out / "init" / f"{name}.tri"
        IO.write_tri_state_dec(str(inits[name]), 8, cells, prec_bits=C.PREC)

    def one(name):
        d, rc, el = C.engine(name, ["--init-file", str(inits[name]), "--steps", str(steps), "--save-steps", ",".join(map(str, save))])
        print(name, "rc", rc, el, "s", flush=True)
        return {"name": name, "eps_on_i_j_k": {a: str(v) for a, v in RUNS[name].items()}, "rc": rc, "elapsed_sec": el, "init_file_sha256": C.sha256(inits[name])}

    with concurrent.futures.ThreadPoolExecutor(max_workers=2) as ex:
        runs = list(ex.map(one, RUNS))
    (out / "summary.json").write_text(json.dumps(
        {"engine_sha256": C.sha256(C.ENGINE), "prec_bits": C.PREC, "threads_per_run": 1, "steps": steps,
         "saved_steps": "every step 0..200, then tau mod 20 in {0,1}", "number_of_saved_steps": len(save),
         "array": list(ARRAY1), "runs": runs}, indent=1), encoding="utf-8")


if __name__ == "__main__":
    main()
