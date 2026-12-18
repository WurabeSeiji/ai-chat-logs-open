#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""N = 8: the completely packed 8x8x8 (reference run of 12/18) with the ONE cell (0,0,0) multiplied by (1 + eps).  2026-12-18

Instruction of Kihara-san (12/18): raise slightly the value +1 of the cell (0,0,0) of the packed crystal and see, step by
step, how the change propagates; eps = 1/16, 1/1024, 1/640000 (the three values of the N = 64 runs of the same day).
Reference: run_n8_all_64_positions_of_the_8x8x8_filled_with_the_stable_2x2x2_array_to_100_steps_20261218.py
  T[2a+x][2b+y][2c+z] = array1[4x+2y+z], array 1 = (+1,+1,+1,-1,-1,-1,+1,-1), all 512 cells nonzero.
Change (exact rational numbers, no random numbers), made once in the initial value: T[0][0][0] = 1 + eps.
Conditions: same as the reference (engine v0_4 without --seed-all-every-step, 512 bit, every step 0..100 saved).
No division, no normalization.
Usage: python3 <this file> [steps=100]
Output: runs/n8_all_64_positions_filled_and_the_cell_000_times_1_plus_eps_to_100_steps_20261218/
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
EPS = {"1over16": Fraction(1, 16), "1over1024": Fraction(1, 1024), "1over640000": Fraction(1, 640000)}


def main():
    steps = int(sys.argv[1]) if len(sys.argv) > 1 else 100
    out = C.HERE / "runs" / "n8_all_64_positions_filled_and_the_cell_000_times_1_plus_eps_to_100_steps_20261218"
    if out.exists():
        raise SystemExit(f"{out} already exists. Move it away before running again.")
    (out / "init").mkdir(parents=True)
    C.OUT = out
    C.THREADS = 1
    runs = []
    for tag, eps in EPS.items():
        cells = {(2 * a + x, 2 * b + y, 2 * c + z): ARRAY1[4 * x + 2 * y + z]
                 for a in R4 for b in R4 for c in R4 for x in R2 for y in R2 for z in R2}
        assert len(cells) == 512 and cells[(0, 0, 0)] == 1
        cells[(0, 0, 0)] = 1 + eps
        name = f"cell_000_times_1_plus_{tag}"
        init = out / "init" / f"{name}.tri"
        IO.write_tri_state_dec(str(init), 8, cells, prec_bits=C.PREC)
        d, rc, el = C.engine(name, ["--init-file", str(init), "--steps", str(steps),
                                    "--save-steps", ",".join(map(str, range(steps + 1)))])
        runs.append({"name": name, "eps": str(eps), "cell": [0, 0, 0], "rc": rc, "elapsed_sec": el, "init_file_sha256": C.sha256(init)})
        print(name, "rc", rc, el, "s", flush=True)
    (out / "summary.json").write_text(json.dumps(
        {"engine_sha256": C.sha256(C.ENGINE), "prec_bits": C.PREC, "steps": steps, "array": list(ARRAY1), "runs": runs}, indent=1), encoding="utf-8")


if __name__ == "__main__":
    main()
