#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""N = 64: the base-point state with ONE cell multiplied by (1 + eps), long run to 100,000 steps.  2026-12-18

Instruction of Kihara-san (12/18): "(1+ε)倍の走行をもっと長く実行してください".
In the 5000-step runs of the same day
  (run_n64_base_point_state_with_the_2x2x2_array_changed_in_one_block_only_other_stable_array_or_one_cell_times_1_plus_eps_20261218.py)
these three runs were the only ones that did not freeze: I1/S2 kept growing, with growing increments (eps = 1/16).
Here the same three initial values (built by the same functions of that file: background array 1 on ik_67__j_01 in all
512 blocks, the cell (6, 0, 6) of the block (0,0,0) multiplied by 1 + eps, eps = 1/16, 1/1024, 1/640000) are run again
from tau = 0 to 100,000 steps.  The first 5000 steps repeat the earlier run (same engine, same precision).
States are saved at the same steps as before up to 5000 and then every 1000 steps.
Conditions: engine v0_4 without --seed-all-every-step, 512 bit.  No division, no normalization, no random numbers.
Usage: python3 <this file> [steps=100000] [name of the output folder under runs/]
Output: runs/n64_base_point_state_with_one_cell_times_1_plus_eps_in_one_block_long_run_to_100000_steps_20261218/
"""
import concurrent.futures
import importlib.util
import json
import pathlib
import sys

sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location(
    "B5000", HERE / "run_n64_base_point_state_with_the_2x2x2_array_changed_in_one_block_only_other_stable_array_or_one_cell_times_1_plus_eps_20261218.py")
M = importlib.util.module_from_spec(spec)
spec.loader.exec_module(M)
C, IO = M.C, M.IO
DEFAULT_OUT = "n64_base_point_state_with_one_cell_times_1_plus_eps_in_one_block_long_run_to_100000_steps_20261218"


def run_one(name, info, cells, steps):
    init = M.OUT / "init" / f"{name}.tri"
    IO.write_tri_state_dec(str(init), 64, cells, prec_bits=C.PREC)
    save = [x for x in sorted(set(C.SAVE1) | set(C.SAVE2) | set(range(5000, steps + 1, 1000)) | {steps}) if x <= steps]
    d, rc, el = C.engine(name, ["--init-file", str(init), "--steps", str(steps), "--save-steps", ",".join(map(str, save))])
    return dict(info, name=name, steps=steps, rc=rc, elapsed_sec=el, init_file_sha256=C.sha256(init))


def main():
    steps = int(sys.argv[1]) if len(sys.argv) > 1 else 100000
    M.OUT = C.HERE / "runs" / (sys.argv[2] if len(sys.argv) > 2 else DEFAULT_OUT)
    if M.OUT.exists():
        raise SystemExit(f"{M.OUT} already exists. Move it away before running again.")
    (M.OUT / "init").mkdir(parents=True)
    C.OUT = M.OUT
    C.THREADS = 3
    todo = [c for c in M.cases() if c[1]["kind"] == "B"]
    assert len(todo) == 3
    M.note(f"start: engine sha256={C.sha256(C.ENGINE)} steps={steps} prec={C.PREC} threads per run={C.THREADS} runs={len(todo)}")
    results = []
    with concurrent.futures.ThreadPoolExecutor(max_workers=3) as ex:
        futs = [ex.submit(run_one, n, i, c, steps) for n, i, c in todo]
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
