#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""N = 8: the completely packed 8x8x8 with EVERY cell multiplied by a common amplitude (1/2 or 1/16), reference and the
three neighbours of the cell (0,0,0) times (1 + eps), long run to 40000 steps.  2026-12-20

Kihara-san (12/20): "ギチギチの最新の実験と同じ実験を、唸りの基準がかわならいかを検証するために、1/2で、４００００まで走行させて基準をとりなおしてみてください。"
Question: Tri is homogeneous of degree 3, so multiplying every cell by one number should leave every ratio between cells,
and therefore the displacement u and the beat, unchanged.  This is a statement from the form of the formula; here it is
checked with the same three runs as on 12/19 (reference, main run with different eps, control with equal eps).
Two amplitudes:
  1/2  : the amplitude named in the instruction.  It is the balance amplitude of the single 2x2x2 array (Tri^2 = identity
         exactly, see analysis_tri_on_2x2x2_expansion_..._20261220.py).  In the packed 8x8x8 the magnitude still grows
         (log2 of a cell: L -> 3L + 8, starting from -1).
  1/16 : the balance amplitude of the packed 8x8x8 itself (L = -4 is the fixed point of L -> 3L + 8).  Added by Claude Code
         because the purpose is a reference whose magnitude does not move; declared in the report.
Initial values: those of the 12/19 run
  run_n8_..._reference_and_three_neighbours_of_cell_000_times_1_plus_eps_different_or_equal_along_i_j_k_long_run_to_40000_steps_20261219.py
with every cell multiplied by the amplitude (exact fractions; the seeds are the same factors 1 + eps on the same three cells).
No random numbers.
Conditions: the same as on 12/19 (engine v0_4 without --seed-all-every-step, 512 bit, 1 thread per run, three runs side by side).
Saved steps: every step 0..200, and every tau with tau mod 20 in {0, 1} up to the end (the same as on 12/19).
No division, no normalization during the run.
Usage: python3 <this file> [steps=40000]
Output: runs/n8_all_64_positions_filled_every_cell_times_1over2_or_1over16_reference_and_three_neighbours_of_cell_000_times_1_plus_eps_long_run_to_40000_steps_20261220/amplitude_<a>/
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
AMPLITUDES = {"amplitude_1over2": Fraction(1, 2), "amplitude_1over16": Fraction(1, 16)}
RUNS = {
    "reference_no_change": {},
    "different_eps_i_1over16__j_1over32__k_1over64": {"i": Fraction(1, 16), "j": Fraction(1, 32), "k": Fraction(1, 64)},
    "equal_eps_1over16_on_i_j_k": {"i": Fraction(1, 16), "j": Fraction(1, 16), "k": Fraction(1, 16)},
}
R = C.HERE / "runs"


def main():
    steps = int(sys.argv[1]) if len(sys.argv) > 1 else 40000
    top = R / "n8_all_64_positions_filled_every_cell_times_1over2_or_1over16_reference_and_three_neighbours_of_cell_000_times_1_plus_eps_long_run_to_40000_steps_20261220"
    if top.exists():
        raise SystemExit(f"{top} already exists. Move it away before running again.")
    save = sorted(set(range(201)) | {t for t in range(steps + 1) if t % 20 in (0, 1)} | {steps})
    save = [t for t in save if t <= steps]
    summary = {"engine_sha256": C.sha256(C.ENGINE), "prec_bits": C.PREC, "threads_per_run": 1, "steps": steps,
               "saved_steps": "every step 0..200, then tau mod 20 in {0,1}", "number_of_saved_steps": len(save),
               "array": list(ARRAY1), "amplitudes": {}}
    for aname, amp in AMPLITUDES.items():
        out = top / aname
        (out / "init").mkdir(parents=True)
        C.OUT = out
        C.THREADS = 1
        inits = {}
        for name, eps in RUNS.items():
            cells = {(2 * a + x, 2 * b + y, 2 * c + z): ARRAY1[4 * x + 2 * y + z] * amp
                     for a in R4 for b in R4 for c in R4 for x in R2 for y in R2 for z in R2}
            for axis, e in eps.items():
                assert cells[NEIGHBOURS[axis]] == EXPECT[axis] * amp
                cells[NEIGHBOURS[axis]] = cells[NEIGHBOURS[axis]] * (1 + e)
            init = out / "init" / f"{name}.tri"
            IO.write_tri_state_dec(str(init), 8, cells, prec_bits=C.PREC)
            inits[name] = init

        def one(name):
            d, rc, el = C.engine(name, ["--init-file", str(inits[name]), "--steps", str(steps), "--save-steps", ",".join(map(str, save))])
            print(aname, name, "rc", rc, el, "s", flush=True)
            return {"name": name, "eps": {a: str(e) for a, e in RUNS[name].items()}, "rc": rc, "elapsed_sec": el,
                    "init_file_sha256": C.sha256(inits[name])}

        with concurrent.futures.ThreadPoolExecutor(max_workers=3) as ex:
            summary["amplitudes"][aname] = {"amplitude": str(amp), "runs": list(ex.map(one, RUNS))}
    (top / "summary.json").write_text(json.dumps(summary, indent=1), encoding="utf-8")


if __name__ == "__main__":
    main()
