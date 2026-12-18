#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""N = 64: the base-point state (stable period-2 sign array on the same 8 cells of every one of the 512 blocks),
with the 2x2x2 array changed in ONE block only.  2026-12-18

Instruction of Kihara-san (12/18): "意味があるのはN64で一区画だけ2x2の値を変えてみるのでは？" ... "次の実験進めて".
(N = 8 has one block only, so changing it changes the state itself; the experiment is at N = 64.)

Background (same as the N = 64 run of 12/16, place ik_67__j_01, array 1):
  index = 8 * (block 0..7) + (inner 0..7) for each of the three indices; in every block (I, J, K) the array
  (+1,+1,+1,-1,-1,-1,+1,-1) on the inner cells i, k in {6,7}, j in {0,1}.  4096 nonzero cells.
Change, in the block (I, J, K) = (0, 0, 0) only (no random numbers, exact values):
  A. the array is replaced by another of the 8 stable period-2 arrays (arrays 2..8 in the numbering of
     run_n8_period_2_sign_arrays_..._20261216.py: the order of stable_period_2_arrays()): 7 runs.
     All magnitudes stay 1; only the sign pattern of that block differs.
  B. one cell (inner (i, j, k) = (6, 0, 6), value +1) is multiplied by 1 + eps,
     eps = 1/16, 1/1024, 1/640000 (written as exact fractions; 1/640000 is rounded to 512 bit by the engine): 3 runs.
Conditions: engine v0_4 without --seed-all-every-step (nothing is added after the start), 512 bit.
  No division, no normalization.  The change is made once, in the initial value.
Usage: python3 <this file> [steps=400] [name of the output folder under runs/ (for a timing trial)]
Output: runs/n64_base_point_state_with_the_2x2x2_array_changed_in_one_block_only_20261218/
"""
import concurrent.futures
import importlib.util
import json
import sys
import time
from fractions import Fraction

sys.dont_write_bytecode = True
import check_n8_v0_4_vs_v0_3_stepwise_runs_20261215 as C  # noqa: E402  (engine, precision, saved steps)
sys.path.insert(0, str(C.HERE.parent))
import tri_engine_io as IO  # noqa: E402

spec = importlib.util.spec_from_file_location(
    "N8", C.HERE / "run_n8_period_2_sign_arrays_placed_on_the_8_cells_of_the_degenerate_states_no_seed_to_40000_20261216.py")
N8 = importlib.util.module_from_spec(spec)
spec.loader.exec_module(N8)

DEFAULT_OUT = "n64_base_point_state_with_the_2x2x2_array_changed_in_one_block_only_20261218"
P = (6, 7)
ARRAYS = N8.stable_period_2_arrays()          # 8 arrays; array m = ARRAYS[m - 1]
ARRAY1 = (1, 1, 1, -1, -1, -1, 1, -1)
assert len(ARRAYS) == 8 and ARRAY1 in ARRAYS
R2, R8 = range(2), range(8)
EPS = {"1over16": Fraction(1, 16), "1over1024": Fraction(1, 1024), "1over640000": Fraction(1, 640000)}
OUT = None


def note(msg):
    line = time.strftime("%Y-%m-%d %H:%M:%S ") + msg
    print(line, flush=True)
    with open(OUT / "progress.txt", "a", encoding="utf-8") as f:
        f.write(line + "\n")


def background():
    return {(8 * I + P[a], 8 * J + b, 8 * K + P[c]): ARRAY1[4 * a + 2 * b + c]
            for I in R8 for J in R8 for K in R8 for a in R2 for b in R2 for c in R2}


def cases():
    out = []
    for m, arr in enumerate(ARRAYS, start=1):
        if arr == ARRAY1:
            continue
        cells = background()
        for a in R2:
            for b in R2:
                for c in R2:
                    cells[(P[a], b, P[c])] = arr[4 * a + 2 * b + c]
        out.append((f"block_000_replaced_by_stable_array_{m}", {"kind": "A", "array": list(arr), "array_number": m}, cells))
    for tag, eps in EPS.items():
        cells = background()
        assert cells[(P[0], 0, P[0])] == 1
        cells[(P[0], 0, P[0])] = 1 + eps
        out.append((f"block_000_one_cell_606_times_1_plus_{tag}", {"kind": "B", "eps": str(eps), "cell": [P[0], 0, P[0]]}, cells))
    return out


def run_one(name, info, cells, steps):
    init = OUT / "init" / f"{name}.tri"
    IO.write_tri_state_dec(str(init), 64, cells, prec_bits=C.PREC)
    save = [x for x in sorted(set(C.SAVE1) | set(C.SAVE2)) if x <= steps]
    d, rc, el = C.engine(name, ["--init-file", str(init), "--steps", str(steps), "--save-steps", ",".join(map(str, save))])
    return dict(info, name=name, steps=steps, rc=rc, elapsed_sec=el, init_file_sha256=C.sha256(init))


def main():
    global OUT
    steps = int(sys.argv[1]) if len(sys.argv) > 1 else 400
    OUT = C.HERE / "runs" / (sys.argv[2] if len(sys.argv) > 2 else DEFAULT_OUT)
    only = sys.argv[3].split(",") if len(sys.argv) > 3 else None
    if OUT.exists():
        raise SystemExit(f"{OUT} already exists. Move it away before running again.")
    (OUT / "init").mkdir(parents=True)
    C.OUT = OUT
    C.THREADS = 2
    todo = [c for c in cases() if only is None or c[0] in only]
    note(f"start: engine sha256={C.sha256(C.ENGINE)} steps={steps} prec={C.PREC} threads per run={C.THREADS} runs={len(todo)}")
    note("stable arrays in order: " + json.dumps([list(a) for a in ARRAYS]))
    results = []
    with concurrent.futures.ThreadPoolExecutor(max_workers=5) as ex:
        futs = [ex.submit(run_one, n, i, c, steps) for n, i, c in todo]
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
