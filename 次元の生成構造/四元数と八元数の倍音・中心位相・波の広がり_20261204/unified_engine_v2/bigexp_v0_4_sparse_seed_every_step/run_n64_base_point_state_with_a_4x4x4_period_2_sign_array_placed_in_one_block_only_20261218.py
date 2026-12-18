#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""N = 64: the base-point state with a 4x4x4 period-2 sign array placed in ONE block.  2026-12-18

Suggestion of Kihara-san (12/18): "どれか数パターンおいてみて実験しては？" after the exhaustive searches of the same day
  (3x3x3 sign arrays: no period-2 array, only product forms; 4x4x4 arrays built from the 8 stable 2x2x2 arrays:
   68,864 period-2 arrays, multipliers 8, 16, 32).
  search_4x4x4_sign_arrays_built_from_2x2x2_stable_arrays_tensor_products_and_all_8_to_8_block_choices_exact_integers_20261218.py

Background (same as the N = 64 run of 12/16, place ik_67__j_01, array 1): in every block (I, J, K) the array
  (+1,+1,+1,-1,-1,-1,+1,-1) on the inner cells i in {6,7}, j in {0,1}, k in {6,7}.
Change, in the block (0, 0, 0) only (exact integers, no random numbers), made once in the initial value:
  a 4x4x4 sign array on the inner cells i in {4,5,6,7}, j in {0,1,2,3}, k in {4,5,6,7}.
  The 4x4x4 array is given by the number (1-8) of the stable 2x2x2 array in each of its 8 sub-blocks (A, B, C in {0,1}):
    cell (4 + 2A + a, 2B + b, 4 + 2C + c) = stable_array[choice[4A + 2B + C]][4a + 2b + c].
  The sub-block (A, B, C) = (1, 0, 1) is the 8 cells of the background; all five patterns have array 1 there,
  so the background cells keep their values and the change is the 56 added cells.
  Patterns (class in the 4x4x4 search: multiplier, cells whose sign changes per step out of 64):
    all_sub_blocks_array_1__tensor_product__multiplier_32     1 1 1 1 1 1 1 1   (ones (x) array 1: the structure of the base point)
    tensor_product_of_two_stable_arrays__multiplier_16        1 8 1 8 1 1 1 1
    four_pairs_of_stable_arrays__multiplier_16                1 4 2 3 4 1 3 2
    four_pairs_of_stable_arrays__multiplier_8__32_flips       1 5 7 4 3 1 3 2
    two_pairs_of_stable_arrays__multiplier_8__16_flips        3 6 3 3 8 1 1 1
  Each is the first row of its class, in the order of the search output, that has array 1 in the sub-block (1,0,1).
Conditions: engine v0_4 without --seed-all-every-step, 512 bit.  No division, no normalization.
Usage: python3 <this file> [steps=5000] [name of the output folder under runs/ (for a timing trial)]
Output: runs/n64_base_point_state_with_a_4x4x4_period_2_sign_array_placed_in_one_block_only_20261218/
"""
import concurrent.futures
import json
import sys
import time

sys.dont_write_bytecode = True
import check_n8_v0_4_vs_v0_3_stepwise_runs_20261215 as C  # noqa: E402  (engine, precision, saved steps)
sys.path.insert(0, str(C.HERE.parent))
import tri_engine_io as IO  # noqa: E402
import run_n8_period_2_sign_arrays_placed_on_the_8_cells_of_the_degenerate_states_no_seed_to_40000_20261216 as S16  # noqa: E402

DEFAULT_OUT = "n64_base_point_state_with_a_4x4x4_period_2_sign_array_placed_in_one_block_only_20261218"
P = (6, 7)
ARRAY1 = (1, 1, 1, -1, -1, -1, 1, -1)
R2, R8 = range(2), range(8)
STABLE = S16.stable_period_2_arrays()
assert STABLE[0] == ARRAY1 and len(STABLE) == 8
PLACES = {"all_sub_blocks_array_1__tensor_product__multiplier_32": (1, 1, 1, 1, 1, 1, 1, 1),
          "tensor_product_of_two_stable_arrays__multiplier_16": (1, 8, 1, 8, 1, 1, 1, 1),
          "four_pairs_of_stable_arrays__multiplier_16": (1, 4, 2, 3, 4, 1, 3, 2),
          "four_pairs_of_stable_arrays__multiplier_8__32_flips": (1, 5, 7, 4, 3, 1, 3, 2),
          "two_pairs_of_stable_arrays__multiplier_8__16_flips": (3, 6, 3, 3, 8, 1, 1, 1)}
OUT = None


def note(msg):
    line = time.strftime("%Y-%m-%d %H:%M:%S ") + msg
    print(line, flush=True)
    with open(OUT / "progress.txt", "a", encoding="utf-8") as f:
        f.write(line + "\n")


def placed_cells(place):
    ch = PLACES[place]
    assert ch[5] == 1
    return {(4 + 2 * A + a, 2 * B + b, 4 + 2 * Cc + c): STABLE[ch[4 * A + 2 * B + Cc] - 1][4 * a + 2 * b + c]
            for A in R2 for B in R2 for Cc in R2 for a in R2 for b in R2 for c in R2}


def cells_for(place):
    cells = {(8 * I + P[a], 8 * J + b, 8 * K + P[c]): ARRAY1[4 * a + 2 * b + c]
             for I in R8 for J in R8 for K in R8 for a in R2 for b in R2 for c in R2}
    assert len(cells) == 4096
    new = placed_cells(place)
    assert len(new) == 64 and all(cells[idx] == v for idx, v in new.items() if idx in cells)
    cells.update(new)
    assert len(cells) == 4096 + 56
    return cells


def run_one(place, steps):
    name = f"block_000_4x4x4__{place}"
    init = OUT / "init" / f"{name}.tri"
    IO.write_tri_state_dec(str(init), 64, cells_for(place), prec_bits=C.PREC)
    save = [x for x in sorted(set(C.SAVE1) | set(C.SAVE2) | set(range(3, 30))) if x <= steps]
    d, rc, el = C.engine(name, ["--init-file", str(init), "--steps", str(steps), "--save-steps", ",".join(map(str, save))])
    return {"name": name, "stable_array_number_in_sub_blocks_000_to_111": list(PLACES[place]),
            "place_in_block_000": {"i": [4, 5, 6, 7], "j": [0, 1, 2, 3], "k": [4, 5, 6, 7]}, "steps": steps, "rc": rc,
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
    with concurrent.futures.ThreadPoolExecutor(max_workers=5) as ex:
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
