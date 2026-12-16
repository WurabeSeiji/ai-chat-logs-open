#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""N = 512, no seed: the representative stable period-2 sign array of the 2x2x2 system, placed on the 8 cells of
the degenerate states inside every one of the 64x64x64 = 262144 blocks.  First 10 steps.  2026-12-16

Instruction of Kihara-san (12/16):
  "N＝512も同様にテストできませんか？一つだけ選んでτ4000程度まで走行させてみてはどうですか？"
  (after the estimate of about 12 minutes per step:) "では10歩走らせてから結果を見て100歩まで走らせましょう"

Initial values (no random numbers, exact integers +-1):
  index of the 512x512x512 array = 8 * (block number 0..63) + (inner index 0..7), for each of the three indices;
  in every block: the array (+1,+1,+1,-1,-1,-1,+1,-1) (array 1 of the N = 8 and N = 64 runs of the same day)
  on the inner cells i, k in {6,7}, j in {0,1}.  262144 blocks x 8 cells = 2097152 cells; all other cells are 0.
Conditions: engine v0_4 without --seed-all-every-step (no seed at all), 512 bit, 10 threads, 10 steps;
  states saved at steps 0, 1, 2, 9, 10 (step 10 is the start of the continuation to 100 steps).
  No division, no normalization.
Measured before the run (scratch folder, 3-4 steps): N = 64: 0.025 s per step, N = 128: 0.75 s, N = 256: 23 s;
  estimate for N = 512: about 12 minutes per step.
Usage: python3 <this file>
Output: runs/n512_period_2_sign_array_placed_on_the_8_cells_in_every_one_of_the_262144_blocks_no_seed_20261216/first_10_steps/
"""
import json
import sys
import time

sys.dont_write_bytecode = True
import check_n8_v0_4_vs_v0_3_stepwise_runs_20261215 as C  # noqa: E402  (engine, precision)
sys.path.insert(0, str(C.HERE.parent))
import tri_engine_io as IO  # noqa: E402

OUT = C.HERE / "runs" / "n512_period_2_sign_array_placed_on_the_8_cells_in_every_one_of_the_262144_blocks_no_seed_20261216"
P = (6, 7)
ARRAY = (1, 1, 1, -1, -1, -1, 1, -1)
R2, R64 = range(2), range(64)
STEPS = 10


def note(msg):
    line = time.strftime("%Y-%m-%d %H:%M:%S ") + msg
    print(line, flush=True)
    with open(OUT / "progress.txt", "a", encoding="utf-8") as f:
        f.write(line + "\n")


def main():
    if OUT.exists():
        raise SystemExit(f"{OUT} already exists. Move it away before running again.")
    (OUT / "init").mkdir(parents=True)
    C.OUT = OUT
    C.THREADS = 10
    init = OUT / "init" / "all_262144_blocks__ik_67__j_01__array_1.tri"
    cells = {(8 * I + P[a], 8 * J + b, 8 * K + P[c]): ARRAY[4 * a + 2 * b + c]
             for I in R64 for J in R64 for K in R64 for a in R2 for b in R2 for c in R2}
    IO.write_tri_state_dec(str(init), 512, cells, prec_bits=C.PREC)
    note(f"start: engine sha256={C.sha256(C.ENGINE)} steps={STEPS} prec={C.PREC} threads={C.THREADS} cells={len(cells)}")
    d, rc, el = C.engine("first_10_steps", ["--init-file", str(init), "--steps", str(STEPS), "--save-steps", "0,1,2,9,10"])
    res = {"name": "first_10_steps", "pair_ik": list(P), "pair_j": [0, 1], "array": list(ARRAY), "blocks": 262144,
           "steps": STEPS, "rc": rc, "elapsed_sec": el, "init_file_sha256": C.sha256(init)}
    (OUT / "summary_first_10_steps.json").write_text(json.dumps(
        {"engine_sha256": C.sha256(C.ENGINE), "prec_bits": C.PREC, "threads": C.THREADS, "run": res}, ensure_ascii=False, indent=1), encoding="utf-8")
    note(f"done: rc={rc} {el} s")


if __name__ == "__main__":
    main()
