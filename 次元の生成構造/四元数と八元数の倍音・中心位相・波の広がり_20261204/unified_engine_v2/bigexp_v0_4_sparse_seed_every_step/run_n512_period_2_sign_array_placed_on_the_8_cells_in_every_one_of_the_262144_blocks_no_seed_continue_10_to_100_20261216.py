#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""N = 512, no seed: continuation of the run of
run_n512_period_2_sign_array_placed_on_the_8_cells_in_every_one_of_the_262144_blocks_no_seed_first_10_steps_20261216.py
from its saved state at tau = 10 to tau = 100 (90 steps).  2026-12-16

Instruction of Kihara-san (12/16): "では10歩走らせてから結果を見て100歩まで走らせましょう"
Result of the first 10 steps (readout_n512_period_2_sign_array_in_every_one_of_the_262144_blocks_no_seed_cells_signs_and_trajectory_20261216.py):
  2097152 nonzero cells at every step, the 5 saved states on the cells of the start with identical magnitudes and
  the expected signs, c = -1; about 13 minutes per step.
Conditions: the same engine and options as the first 10 steps (v0_4 without --seed-all-every-step, 512 bit,
  10 threads); starts from first_10_steps/states/state_tau_000010.tri2; states saved at
  tau = 11, 20, 30, ..., 90, 99, 100.  No division, no normalization.
The engine sha256 must be the one recorded by the first 10 steps; otherwise nothing is run.
Usage: python3 <this file>
Output: runs/n512_period_2_sign_array_placed_on_the_8_cells_in_every_one_of_the_262144_blocks_no_seed_20261216/continue_10_to_100/
"""
import json
import sys
import time

sys.dont_write_bytecode = True
import check_n8_v0_4_vs_v0_3_stepwise_runs_20261215 as C  # noqa: E402  (engine, precision)

OUT = C.HERE / "runs" / "n512_period_2_sign_array_placed_on_the_8_cells_in_every_one_of_the_262144_blocks_no_seed_20261216"
NAME = "continue_10_to_100"


def note(msg):
    line = time.strftime("%Y-%m-%d %H:%M:%S ") + msg
    print(line, flush=True)
    with open(OUT / "progress.txt", "a", encoding="utf-8") as f:
        f.write(line + "\n")


def main():
    first = json.loads((OUT / "summary_first_10_steps.json").read_text(encoding="utf-8"))
    if first["engine_sha256"] != C.sha256(C.ENGINE) or first["run"]["rc"] != 0:
        raise SystemExit("the engine differs from the one of the first 10 steps, or the first 10 steps did not complete")
    src = OUT / "first_10_steps" / "states" / "state_tau_000010.tri2"
    C.OUT = OUT
    C.THREADS = 10
    save = [11] + list(range(20, 100, 10)) + [99, 100]
    note(f"continue: from {src.name} sha256={C.sha256(src)} steps=90 prec={C.PREC} threads={C.THREADS}")
    d, rc, el = C.engine(NAME, ["--init-file", str(src), "--steps", "90", "--save-steps", ",".join(map(str, save))])
    (OUT / "summary_continue_10_to_100.json").write_text(json.dumps(
        {"engine_sha256": C.sha256(C.ENGINE), "prec_bits": C.PREC, "threads": C.THREADS,
         "run": {"name": NAME, "start_state_sha256": C.sha256(src), "tau_start": 10, "steps": 90, "rc": rc, "elapsed_sec": el}},
        ensure_ascii=False, indent=1), encoding="utf-8")
    note(f"done {NAME}: rc={rc} {el} s")


if __name__ == "__main__":
    main()
