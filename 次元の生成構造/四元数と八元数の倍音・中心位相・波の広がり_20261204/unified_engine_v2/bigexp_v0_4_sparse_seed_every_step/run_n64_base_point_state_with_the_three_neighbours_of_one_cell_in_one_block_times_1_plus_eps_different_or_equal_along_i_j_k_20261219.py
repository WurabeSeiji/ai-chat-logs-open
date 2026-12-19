#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""N = 64: the base-point state with the THREE neighbours of one cell, in ONE block, multiplied by (1 + eps),
with eps different along i, j, k (main run) or equal (control).  2026-12-19

Instruction of Kihara-san (12/19): "方向がよめるかどうか？が最初でしょう、IJK方向にことなる種を置いてみますか？" -> "はしらせてください。"
Question: can the three indices be told apart at a static (or slowly moving) state?  In the runs of 12/18 with ONE cell
times (1 + eps) the block classes I and K had the same magnitude and J another one: Tri commutes with the exchange of
the first and third index, so a change that treats i and k alike cannot separate them.  Here the change itself treats
the three indices differently.

Background (same as the runs of 12/18, built by the same function): array 1 = (+1,+1,+1,-1,-1,-1,+1,-1) on the inner
cells i, k in {6,7}, j in {0,1} of every one of the 512 blocks.  4096 nonzero cells.
Change, in the block (0,0,0) only, once in the initial value (exact fractions, no random numbers).  Starting from the
corner cell (6,0,6), its neighbour along each index is multiplied by 1 + eps (the sign of the cell is kept):
    neighbour along i: cell (7,0,6), value -1
    neighbour along j: cell (6,1,6), value +1
    neighbour along k: cell (6,0,7), value +1
  different_eps_i_1over16__j_1over32__k_1over64 : eps = 1/16, 1/32, 1/64 along i, j, k   (main run)
  equal_eps_1over16_on_i_j_k                   : eps = 1/16 on all three                (control)
What decides the question: in the main run the block classes I, J, K take three different magnitudes, AND in the
control I and K stay equal.  (Readout: the same quantities as the readout of 12/18.)
Conditions: engine v0_4 without --seed-all-every-step, 512 bit, 2 threads per run, saved steps as on 12/18.
No division, no normalization.
Usage: python3 <this file> [steps=5000] [name of the output folder under runs/]
Output: runs/n64_base_point_state_with_three_neighbours_of_one_cell_times_1_plus_eps_different_or_equal_along_i_j_k_20261219/
"""
import concurrent.futures
import importlib.util
import json
import pathlib
import sys
from fractions import Fraction

sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location(
    "B5000", HERE / "run_n64_base_point_state_with_the_2x2x2_array_changed_in_one_block_only_other_stable_array_or_one_cell_times_1_plus_eps_20261218.py")
M = importlib.util.module_from_spec(spec)
spec.loader.exec_module(M)
C = M.C
DEFAULT_OUT = "n64_base_point_state_with_three_neighbours_of_one_cell_times_1_plus_eps_different_or_equal_along_i_j_k_20261219"
NEIGHBOURS = {"i": (7, 0, 6), "j": (6, 1, 6), "k": (6, 0, 7)}
RUNS = {
    "different_eps_i_1over16__j_1over32__k_1over64": {"i": Fraction(1, 16), "j": Fraction(1, 32), "k": Fraction(1, 64)},
    "equal_eps_1over16_on_i_j_k": {"i": Fraction(1, 16), "j": Fraction(1, 16), "k": Fraction(1, 16)},
}


def cases():
    out = []
    for name, eps in RUNS.items():
        cells = M.background()
        assert len(cells) == 4096
        expect = {"i": -1, "j": 1, "k": 1}
        for axis, cell in NEIGHBOURS.items():
            assert cells[cell] == expect[axis]
            cells[cell] = cells[cell] * (1 + eps[axis])
        info = {"kind": "three_neighbours", "corner_cell": [6, 0, 6],
                "cells": {a: list(c) for a, c in NEIGHBOURS.items()}, "eps": {a: str(e) for a, e in eps.items()},
                "values": {a: str(cells[c]) for a, c in NEIGHBOURS.items()}}
        out.append((name, info, cells))
    return out


def main():
    steps = int(sys.argv[1]) if len(sys.argv) > 1 else 5000
    M.OUT = C.HERE / "runs" / (sys.argv[2] if len(sys.argv) > 2 else DEFAULT_OUT)
    if M.OUT.exists():
        raise SystemExit(f"{M.OUT} already exists. Move it away before running again.")
    (M.OUT / "init").mkdir(parents=True)
    C.OUT = M.OUT
    C.THREADS = 2
    todo = cases()
    M.note(f"start: engine sha256={C.sha256(C.ENGINE)} steps={steps} prec={C.PREC} threads per run={C.THREADS} runs={len(todo)}")
    results = []
    with concurrent.futures.ThreadPoolExecutor(max_workers=2) as ex:
        futs = [ex.submit(M.run_one, n, i, c, steps) for n, i, c in todo]
        for f in concurrent.futures.as_completed(futs):
            r = f.result()
            results.append(r)
            M.note(f"{r['name']}: rc={r['rc']} {r['elapsed_sec']} s")
    results.sort(key=lambda r: r["name"])
    (M.OUT / "summary.json").write_text(json.dumps(
        {"engine_sha256": C.sha256(C.ENGINE), "prec_bits": C.PREC, "threads_per_run": C.THREADS, "steps": steps,
         "background": {"place": "ik_67__j_01", "array": list(M.ARRAY1), "blocks": 512}, "changed_block": [0, 0, 0],
         "all_completed": all(r["rc"] == 0 for r in results), "runs": results}, ensure_ascii=False, indent=1), encoding="utf-8")
    M.note("done")


if __name__ == "__main__":
    main()
