#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""N = 64: the base-point state with the array moved, in ONE block, to a position that shares only PART of the
inner indices with the background.  2026-12-18

Instruction of Kihara-san (12/18): "内側の添字を一部だけ共有する置き方を実行してください".
Before this (same day): changing the values at the same position, or emptying the block, is absorbed in 2-3 steps into
a product form of the block weights and stops; moving the array to i, k in {2,3} (no shared inner index i, k)
decouples it completely from the background.

Background (same as the N = 64 run of 12/16, place ik_67__j_01, array 1): in every block (I, J, K) the array
  (+1,+1,+1,-1,-1,-1,+1,-1) on the inner cells i in {6,7}, j in {0,1}, k in {6,7}.
Change, in the block (0, 0, 0) only (exact integers, no random numbers), made once in the initial value:
  the 8 cells of the background in that block are set to 0, and the same array is placed on the inner cells
    i in Pi, j in Pj, k in Pk:
  i_67__j_01__k_23   shares i (first index) and j with the background, k differs
  i_23__j_01__k_67   shares k (third index) and j, i differs
  i_67__j_23__k_67   shares i and k, j (second index, the label of the slices) differs
  i_56__j_01__k_56   i and k overlap the background in one value (6) out of two
Conditions: engine v0_4 without --seed-all-every-step, 512 bit.  No division, no normalization.
Usage: python3 <this file> [steps=5000] [name of the output folder under runs/ (for a timing trial)]
Output: runs/n64_base_point_state_with_the_array_moved_in_one_block_sharing_part_of_the_inner_indices_20261218/
"""
import concurrent.futures
import json
import sys
import time

sys.dont_write_bytecode = True
import check_n8_v0_4_vs_v0_3_stepwise_runs_20261215 as C  # noqa: E402  (engine, precision, saved steps)
sys.path.insert(0, str(C.HERE.parent))
import tri_engine_io as IO  # noqa: E402

DEFAULT_OUT = "n64_base_point_state_with_the_array_moved_in_one_block_sharing_part_of_the_inner_indices_20261218"
P = (6, 7)
ARRAY1 = (1, 1, 1, -1, -1, -1, 1, -1)
R2, R8 = range(2), range(8)
PLACES = {"i_67__j_01__k_23": ((6, 7), (0, 1), (2, 3)),
          "i_23__j_01__k_67": ((2, 3), (0, 1), (6, 7)),
          "i_67__j_23__k_67": ((6, 7), (2, 3), (6, 7)),
          "i_56__j_01__k_56": ((5, 6), (0, 1), (5, 6))}
OUT = None


def note(msg):
    line = time.strftime("%Y-%m-%d %H:%M:%S ") + msg
    print(line, flush=True)
    with open(OUT / "progress.txt", "a", encoding="utf-8") as f:
        f.write(line + "\n")


def cells_for(place):
    Pi, Pj, Pk = PLACES[place]
    cells = {(8 * I + P[a], 8 * J + b, 8 * K + P[c]): ARRAY1[4 * a + 2 * b + c]
             for I in R8 for J in R8 for K in R8 for a in R2 for b in R2 for c in R2 if (I, J, K) != (0, 0, 0)}
    assert len(cells) == 4088
    cells.update({(Pi[a], Pj[b], Pk[c]): ARRAY1[4 * a + 2 * b + c] for a in R2 for b in R2 for c in R2})
    assert len(cells) == 4096
    return cells


def run_one(place, steps):
    name = f"block_000_array_moved_to__{place}"
    init = OUT / "init" / f"{name}.tri"
    IO.write_tri_state_dec(str(init), 64, cells_for(place), prec_bits=C.PREC)
    save = [x for x in sorted(set(C.SAVE1) | set(C.SAVE2) | set(range(3, 30))) if x <= steps]
    d, rc, el = C.engine(name, ["--init-file", str(init), "--steps", str(steps), "--save-steps", ",".join(map(str, save))])
    Pi, Pj, Pk = PLACES[place]
    return {"name": name, "place_in_block_000": {"i": list(Pi), "j": list(Pj), "k": list(Pk)}, "steps": steps, "rc": rc,
            "elapsed_sec": el, "init_file_sha256": C.sha256(init)}


def main():
    global OUT
    steps = int(sys.argv[1]) if len(sys.argv) > 1 else 5000
    OUT = C.HERE / "runs" / (sys.argv[2] if len(sys.argv) > 2 else DEFAULT_OUT)
    if OUT.exists():
        raise SystemExit(f"{OUT} already exists. Move it away before running again.")
    (OUT / "init").mkdir(parents=True)
    C.OUT = OUT
    C.THREADS = 2
    note(f"start: engine sha256={C.sha256(C.ENGINE)} steps={steps} prec={C.PREC} threads per run={C.THREADS} runs={len(PLACES)}")
    results = []
    with concurrent.futures.ThreadPoolExecutor(max_workers=4) as ex:
        futs = [ex.submit(run_one, place, steps) for place in PLACES]
        for f in concurrent.futures.as_completed(futs):
            r = f.result()
            results.append(r)
            note(f"{r['name']}: rc={r['rc']} {r['elapsed_sec']} s")
    results.sort(key=lambda r: r["name"])
    (OUT / "summary.json").write_text(json.dumps(
        {"engine_sha256": C.sha256(C.ENGINE), "prec_bits": C.PREC, "threads_per_run": C.THREADS, "steps": steps,
         "background": {"place": "ik_67__j_01", "array": list(ARRAY1), "blocks": 512}, "changed_block": [0, 0, 0],
         "all_completed": all(r["rc"] == 0 for r in results), "runs": results}, ensure_ascii=False, indent=1), encoding="utf-8")
    note("done")


if __name__ == "__main__":
    main()
