#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""N = 8: the completely packed 8x8x8, reference and the THREE neighbours of the cell (0,0,0) times (1 + eps)
(eps different along i, j, k = main run; equal = control), long run to 40000 steps.  2026-12-19

Kihara-san (12/19): "では長期走行してみましょう、これは、３方向ことなるシードあたえていますよね？これがビートのもとのになっている可能性が高いですよ"
Question: in the 100-step runs of the same day the displacement swings with period 2 and on top of it drifts by about
-1.8e-7 per 2 steps.  Is the drift part of a long beat (does it bend and come back), and does the beat depend on the
seeds being different along i, j, k (main run) or equal (control)?
Initial values: exactly those of
  run_n8_all_64_positions_of_the_8x8x8_filled_with_the_stable_2x2x2_array_to_100_steps_20261218.py   (reference)
  run_n8_all_64_positions_filled_with_the_stable_2x2x2_array_and_the_three_neighbours_of_cell_000_times_1_plus_eps_different_or_equal_along_i_j_k_to_100_steps_20261219.py
(the init files are compared with those runs by sha256).  Exact fractions, no random numbers.
Conditions: engine v0_4 without --seed-all-every-step, 512 bit, 1 thread per run, the three runs side by side.
Saved steps: every step 0..200, and every tau with tau mod 20 in {0, 1} (an even step and the next one) up to the end.
No division, no normalization.
Usage: python3 <this file> [steps=40000]
Output: runs/n8_all_64_positions_filled_reference_and_three_neighbours_of_cell_000_times_1_plus_eps_different_or_equal_along_i_j_k_long_run_to_40000_steps_20261219/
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
RUNS = {
    "reference_no_change": {},
    "different_eps_i_1over16__j_1over32__k_1over64": {"i": Fraction(1, 16), "j": Fraction(1, 32), "k": Fraction(1, 64)},
    "equal_eps_1over16_on_i_j_k": {"i": Fraction(1, 16), "j": Fraction(1, 16), "k": Fraction(1, 16)},
}
R = C.HERE / "runs"
OLD = {
    "reference_no_change": R / "n8_all_64_positions_filled_with_the_stable_2x2x2_array_to_100_steps_20261218" / "init",
    "different_eps_i_1over16__j_1over32__k_1over64": R / "n8_all_64_positions_filled_and_three_neighbours_of_cell_000_times_1_plus_eps_different_or_equal_along_i_j_k_to_100_steps_20261219" / "init",
    "equal_eps_1over16_on_i_j_k": R / "n8_all_64_positions_filled_and_three_neighbours_of_cell_000_times_1_plus_eps_different_or_equal_along_i_j_k_to_100_steps_20261219" / "init",
}


def main():
    steps = int(sys.argv[1]) if len(sys.argv) > 1 else 40000
    out = R / "n8_all_64_positions_filled_reference_and_three_neighbours_of_cell_000_times_1_plus_eps_different_or_equal_along_i_j_k_long_run_to_40000_steps_20261219"
    if out.exists():
        raise SystemExit(f"{out} already exists. Move it away before running again.")
    (out / "init").mkdir(parents=True)
    C.OUT = out
    C.THREADS = 1
    save = sorted(set(range(201)) | {t for t in range(steps + 1) if t % 20 in (0, 1)} | {steps})
    save = [t for t in save if t <= steps]
    inits, old_sha = {}, {}
    for name, eps in RUNS.items():
        cells = {(2 * a + x, 2 * b + y, 2 * c + z): ARRAY1[4 * x + 2 * y + z]
                 for a in R4 for b in R4 for c in R4 for x in R2 for y in R2 for z in R2}
        for axis, e in eps.items():
            assert cells[NEIGHBOURS[axis]] == EXPECT[axis]
            cells[NEIGHBOURS[axis]] = cells[NEIGHBOURS[axis]] * (1 + e)
        init = out / "init" / f"{name}.tri"
        IO.write_tri_state_dec(str(init), 8, cells, prec_bits=C.PREC)
        olds = sorted(OLD[name].glob("*.tri"))
        match = [o.name for o in olds if C.sha256(o) == C.sha256(init)]
        assert match, f"{name}: the init file equals none of the init files of the earlier run"
        inits[name], old_sha[name] = init, match[0]

    def one(name):
        d, rc, el = C.engine(name, ["--init-file", str(inits[name]), "--steps", str(steps), "--save-steps", ",".join(map(str, save))])
        print(name, "rc", rc, el, "s", flush=True)
        return {"name": name, "eps": {a: str(e) for a, e in RUNS[name].items()}, "rc": rc, "elapsed_sec": el,
                "init_file_sha256": C.sha256(inits[name]), "same_as_earlier_init_file": old_sha[name]}

    with concurrent.futures.ThreadPoolExecutor(max_workers=3) as ex:
        runs = list(ex.map(one, RUNS))
    (out / "summary.json").write_text(json.dumps(
        {"engine_sha256": C.sha256(C.ENGINE), "prec_bits": C.PREC, "threads_per_run": 1, "steps": steps,
         "saved_steps": "every step 0..200, then tau mod 20 in {0,1}", "number_of_saved_steps": len(save),
         "array": list(ARRAY1), "runs": runs}, indent=1), encoding="utf-8")


if __name__ == "__main__":
    main()
