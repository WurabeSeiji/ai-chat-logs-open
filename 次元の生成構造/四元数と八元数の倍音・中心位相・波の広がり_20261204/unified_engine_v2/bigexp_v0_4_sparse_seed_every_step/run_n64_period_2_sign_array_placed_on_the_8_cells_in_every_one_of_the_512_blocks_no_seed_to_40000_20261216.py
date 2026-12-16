#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""N = 64, no seed: the representative stable period-2 sign array of the 2x2x2 system, placed on the 8 cells of
the degenerate states inside every one of the 8x8x8 = 512 blocks, 40000 steps.  2026-12-16

Instruction of Kihara-san (12/16):
  "N64の場合には8x8x8のマスが8x8x8個あるのでN=8の時の代表的な2x2の置き方を8x8x8置いて同じくτ40000走行させられますか？"

Initial values (no random numbers, exact integers +-1):
  index of the 64x64x64 array = 8 * (block number 0..7) + (inner index 0..7), for each of the three indices;
  in every block (I, J, K): the array (+1,+1,+1,-1,-1,-1,+1,-1) (array 1 of the N = 8 runs of the same day,
  run_n8_period_2_sign_arrays_placed_on_the_8_cells_of_the_degenerate_states_no_seed_to_40000_20261216.py)
  on the inner cells i, k in the pair P, j in {0,1};  P = {2,3}, {4,5}, {6,7}: 3 runs.
  512 blocks x 8 cells = 4096 cells; the other 258048 cells are 0.
Conditions: engine v0_4 without --seed-all-every-step (no seed at all), 512 bit, 40000 steps, saved steps as in the
  N = 8 runs of the same day.  No division, no normalization.
Measured before the run (20 steps, in a scratch folder): 0.025 s per step, 4096 nonzero cells at every step.
Usage: python3 <this file> [steps=40000]
Output: runs/n64_period_2_sign_array_placed_on_the_8_cells_in_every_one_of_the_512_blocks_no_seed_to_40000_20261216/
"""
import concurrent.futures
import json
import sys
import time

sys.dont_write_bytecode = True
import check_n8_v0_4_vs_v0_3_stepwise_runs_20261215 as C  # noqa: E402  (engine, precision, saved steps)
sys.path.insert(0, str(C.HERE.parent))
import tri_engine_io as IO  # noqa: E402

OUT = C.HERE / "runs" / "n64_period_2_sign_array_placed_on_the_8_cells_in_every_one_of_the_512_blocks_no_seed_to_40000_20261216"
PAIRS = {"ik_23__j_01": (2, 3), "ik_45__j_01": (4, 5), "ik_67__j_01": (6, 7)}
ARRAY = (1, 1, 1, -1, -1, -1, 1, -1)
R2, R8 = range(2), range(8)


def note(msg):
    line = time.strftime("%Y-%m-%d %H:%M:%S ") + msg
    print(line, flush=True)
    with open(OUT / "progress.txt", "a", encoding="utf-8") as f:
        f.write(line + "\n")


def run_one(place, P, steps):
    name = f"all_512_blocks__{place}__array_1"
    init = OUT / "init" / f"{name}.tri"
    cells = {(8 * I + P[a], 8 * J + b, 8 * K + P[c]): ARRAY[4 * a + 2 * b + c]
             for I in R8 for J in R8 for K in R8 for a in R2 for b in R2 for c in R2}
    IO.write_tri_state_dec(str(init), 64, cells, prec_bits=C.PREC)
    save = [x for x in sorted(set(C.SAVE1) | set(C.SAVE2) | set(range(5000, 40001, 500)) | {39999}) if x <= steps]
    d, rc, el = C.engine(name, ["--init-file", str(init), "--steps", str(steps), "--save-steps", ",".join(map(str, save))])
    return {"name": name, "place": place, "pair_ik": list(P), "pair_j": [0, 1], "array": list(ARRAY), "blocks": 512,
            "steps": steps, "rc": rc, "elapsed_sec": el, "init_file_sha256": C.sha256(init)}


def main():
    steps = int(sys.argv[1]) if len(sys.argv) > 1 else 40000
    if OUT.exists():
        raise SystemExit(f"{OUT} already exists. Move it away before running again.")
    (OUT / "init").mkdir(parents=True)
    C.OUT = OUT
    C.THREADS = 3
    note(f"start: engine sha256={C.sha256(C.ENGINE)} steps={steps} prec={C.PREC} threads per run={C.THREADS} runs={len(PAIRS)}")
    results = []
    with concurrent.futures.ThreadPoolExecutor(max_workers=3) as ex:
        futs = [ex.submit(run_one, place, P, steps) for place, P in PAIRS.items()]
        for f in concurrent.futures.as_completed(futs):
            r = f.result()
            results.append(r)
            note(f"{r['name']}: rc={r['rc']} {r['elapsed_sec']} s")
    results.sort(key=lambda r: r["name"])
    (OUT / "summary.json").write_text(json.dumps(
        {"engine_sha256": C.sha256(C.ENGINE), "prec_bits": C.PREC, "threads_per_run": C.THREADS, "steps": steps,
         "all_completed": all(r["rc"] == 0 for r in results), "runs": results}, ensure_ascii=False, indent=1), encoding="utf-8")
    note("done")


if __name__ == "__main__":
    main()
