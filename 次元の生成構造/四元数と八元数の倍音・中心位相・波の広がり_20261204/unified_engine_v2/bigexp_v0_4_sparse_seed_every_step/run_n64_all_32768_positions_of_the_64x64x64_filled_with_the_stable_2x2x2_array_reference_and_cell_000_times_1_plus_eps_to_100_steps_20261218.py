#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""N = 64: the 64x64x64 array packed completely with the stable 2x2x2 array (32,768 positions, all 262,144 cells nonzero),
as a reference run, and the same with the ONE cell (0,0,0) multiplied by (1 + eps).  2026-12-18

Same construction as the N = 8 runs of the same day (reference and eps = 1/16, 1/1024, 1/640000):
  T[2a+x][2b+y][2c+z] = array1[4x+2y+z] for all a, b, c in 0..31, array 1 = (+1,+1,+1,-1,-1,-1,+1,-1).
  reference:               no change
  cell_000_times_1_plus_*: T[0][0][0] = 1 + eps  (exact rational numbers, no random numbers), once in the initial value.
Conditions: engine v0_4 without --seed-all-every-step, 512 bit, every step saved.  No division, no normalization.
Usage: python3 <this file> [steps=100] [output folder under runs/] [run names, comma separated; default: all four]
  timing trial of 12/18 (instruction "N64の速度試算だけ実行してください"):
    python3 <this file> 2 trial_timing_n64_packed_20261218 reference
Output: runs/n64_all_32768_positions_filled_reference_and_cell_000_times_1_plus_eps_to_100_steps_20261218/
"""
import json
import sys
from fractions import Fraction

sys.dont_write_bytecode = True
import check_n8_v0_4_vs_v0_3_stepwise_runs_20261215 as C  # noqa: E402
sys.path.insert(0, str(C.HERE.parent))
import tri_engine_io as IO  # noqa: E402

ARRAY1 = (1, 1, 1, -1, -1, -1, 1, -1)
R2, R32 = range(2), range(32)
CASES = {"reference": None, "cell_000_times_1_plus_1over16": Fraction(1, 16),
         "cell_000_times_1_plus_1over1024": Fraction(1, 1024), "cell_000_times_1_plus_1over640000": Fraction(1, 640000)}


def main():
    steps = int(sys.argv[1]) if len(sys.argv) > 1 else 100
    out = C.HERE / "runs" / (sys.argv[2] if len(sys.argv) > 2 else
                             "n64_all_32768_positions_filled_reference_and_cell_000_times_1_plus_eps_to_100_steps_20261218")
    todo = sys.argv[3].split(",") if len(sys.argv) > 3 else list(CASES)
    (out / "init").mkdir(parents=True, exist_ok=True)
    C.OUT = out
    C.THREADS = 10
    runs = []
    for name in todo:
        if (out / name).exists():
            raise SystemExit(f"{out / name} already exists. Move it away before running again.")
        cells = {(2 * a + x, 2 * b + y, 2 * c + z): ARRAY1[4 * x + 2 * y + z]
                 for a in R32 for b in R32 for c in R32 for x in R2 for y in R2 for z in R2}
        assert len(cells) == 262144
        if CASES[name] is not None:
            cells[(0, 0, 0)] = 1 + CASES[name]
        init = out / "init" / f"{name}.tri"
        IO.write_tri_state_dec(str(init), 64, cells, prec_bits=C.PREC)
        d, rc, el = C.engine(name, ["--init-file", str(init), "--steps", str(steps),
                                    "--save-steps", ",".join(map(str, range(steps + 1)))])
        runs.append({"name": name, "eps": None if CASES[name] is None else str(CASES[name]), "rc": rc, "elapsed_sec": el,
                     "init_file_sha256": C.sha256(init)})
        print(name, "rc", rc, el, "s", flush=True)
        (out / f"summary__{'__'.join(todo)}.json").write_text(json.dumps(
            {"engine_sha256": C.sha256(C.ENGINE), "prec_bits": C.PREC, "threads": C.THREADS, "steps": steps,
             "array": list(ARRAY1), "runs": runs}, indent=1), encoding="utf-8")


if __name__ == "__main__":
    main()
