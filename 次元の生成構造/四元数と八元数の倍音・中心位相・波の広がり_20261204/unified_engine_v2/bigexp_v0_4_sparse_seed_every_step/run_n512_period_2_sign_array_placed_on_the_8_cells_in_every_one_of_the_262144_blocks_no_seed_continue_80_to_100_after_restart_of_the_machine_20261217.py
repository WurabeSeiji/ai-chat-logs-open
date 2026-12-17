#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""N = 512, no seed: continuation from tau = 80 to tau = 100 (20 steps).  2026-12-17

The run run_n512_period_2_sign_array_placed_on_the_8_cells_in_every_one_of_the_262144_blocks_no_seed_continue_10_to_100_20261216.py
(tau = 10 -> 100) was interrupted by a restart of the machine on 2026-12-17 at about 10:05, just after it had
written the state of tau = 80.  Its records (continue_10_to_100/: trajectory up to tau = 80, states at
tau = 11, 20, ..., 80) are kept as they are.  The state of tau = 80 is complete (2097160 lines, as the state of
tau = 70; last line complete), sha256 5dc2b4bb7ae8caa4cb432a15528281c729dd52ddfd610130d54ea9ddba721e32.
Instruction of Kihara-san (12/17): "継続してください。"
Conditions: the same engine and options (v0_4 without --seed-all-every-step, 512 bit, 10 threads); starts from
  continue_10_to_100/states/state_tau_000080.tri2; states saved at tau = 90, 99, 100.  No division, no normalization.
The engine sha256 must be the one recorded by the first 10 steps, and the start state must have the sha256
above; otherwise nothing is run.
Usage: python3 <this file>
Output: runs/n512_period_2_sign_array_placed_on_the_8_cells_in_every_one_of_the_262144_blocks_no_seed_20261216/continue_80_to_100/
"""
import json
import sys
import time

sys.dont_write_bytecode = True
import check_n8_v0_4_vs_v0_3_stepwise_runs_20261215 as C  # noqa: E402  (engine, precision)

OUT = C.HERE / "runs" / "n512_period_2_sign_array_placed_on_the_8_cells_in_every_one_of_the_262144_blocks_no_seed_20261216"
NAME = "continue_80_to_100"
START_SHA = "5dc2b4bb7ae8caa4cb432a15528281c729dd52ddfd610130d54ea9ddba721e32"


def note(msg):
    line = time.strftime("%Y-%m-%d %H:%M:%S ") + msg
    print(line, flush=True)
    with open(OUT / "progress.txt", "a", encoding="utf-8") as f:
        f.write(line + "\n")


def main():
    first = json.loads((OUT / "summary_first_10_steps.json").read_text(encoding="utf-8"))
    if first["engine_sha256"] != C.sha256(C.ENGINE) or first["run"]["rc"] != 0:
        raise SystemExit("the engine differs from the one of the first 10 steps, or the first 10 steps did not complete")
    src = OUT / "continue_10_to_100" / "states" / "state_tau_000080.tri2"
    if C.sha256(src) != START_SHA:
        raise SystemExit("the state of tau = 80 is not the one that was checked")
    if (OUT / NAME).exists():
        raise SystemExit(f"{NAME} already exists; nothing is run")
    C.OUT = OUT
    C.THREADS = 10
    note("interrupted: continue_10_to_100 stopped by a restart of the machine after tau = 80 (state of tau = 80 complete)")
    note(f"continue: from {src.name} sha256={START_SHA} steps=20 prec={C.PREC} threads={C.THREADS}")
    d, rc, el = C.engine(NAME, ["--init-file", str(src), "--steps", "20", "--save-steps", "90,99,100"])
    (OUT / "summary_continue_80_to_100.json").write_text(json.dumps(
        {"engine_sha256": C.sha256(C.ENGINE), "prec_bits": C.PREC, "threads": C.THREADS,
         "run": {"name": NAME, "start_state_sha256": START_SHA, "tau_start": 80, "steps": 20, "rc": rc, "elapsed_sec": el}},
        ensure_ascii=False, indent=1), encoding="utf-8")
    note(f"done {NAME}: rc={rc} {el} s")


if __name__ == "__main__":
    main()
