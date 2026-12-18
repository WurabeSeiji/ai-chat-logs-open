#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""N = 64: the base-point state with one cell times (1 + 1/16), run again from tau = 0 to 16,000 steps,
with EVERY step saved from tau = 15,000 to 16,000.  2026-12-18

Why: in the 100,000-step run of the same day
  (run_n64_base_point_state_with_one_cell_times_1_plus_eps_in_one_block_long_run_to_100000_steps_20261218.py)
the per-step increment c leaves -2 at tau = 15,414 and reaches 0 at tau = 15,423, but states were saved only every
1000 steps there, so the transition itself is not on disk.  Kihara-san (12/18): "まずここを再実行できますか" -> "実行してください".
What is the same as that run: the initial value (built by the same functions, eps = 1/16 only), the engine v0_4
without --seed-all-every-step, 512 bit, 3 threads, start at tau = 0.  Nothing of the run is changed.
What differs: the list of saved steps only (the earlier list up to 16,000, plus every step 15,000 ... 16,000).
Check afterwards: the state files of tau = 15,000 and 16,000 (and all other common steps) must be byte-identical
to those of the 100,000-step run; this script compares them and writes the result into summary.json.
No division, no normalization, no random numbers.
Usage: python3 <this file>
Output: runs/n64_base_point_state_with_one_cell_times_1_plus_1over16_rerun_to_16000_every_step_saved_from_15000_to_16000_20261218/
"""
import importlib.util
import json
import pathlib
import sys

sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location(
    "LONG", HERE / "run_n64_base_point_state_with_one_cell_times_1_plus_eps_in_one_block_long_run_to_100000_steps_20261218.py")
L = importlib.util.module_from_spec(spec)
spec.loader.exec_module(L)
M, C, IO = L.M, L.C, L.IO
STEPS = 16000
NAME = "block_000_one_cell_606_times_1_plus_1over16"
OUT = "n64_base_point_state_with_one_cell_times_1_plus_1over16_rerun_to_16000_every_step_saved_from_15000_to_16000_20261218"


def main():
    M.OUT = C.HERE / "runs" / OUT
    if M.OUT.exists():
        raise SystemExit(f"{M.OUT} already exists. Move it away before running again.")
    (M.OUT / "init").mkdir(parents=True)
    C.OUT = M.OUT
    C.THREADS = 3
    todo = [c for c in M.cases() if c[0] == NAME]
    assert len(todo) == 1
    name, info, cells = todo[0]
    init = M.OUT / "init" / f"{name}.tri"
    IO.write_tri_state_dec(str(init), 64, cells, prec_bits=C.PREC)
    old = [x for x in sorted(set(C.SAVE1) | set(C.SAVE2) | set(range(5000, 100001, 1000))) if x <= STEPS]
    save = sorted(set(old) | set(range(15000, STEPS + 1)))
    M.note(f"start: engine sha256={C.sha256(C.ENGINE)} steps={STEPS} prec={C.PREC} threads={C.THREADS} saved steps={len(save)}")
    d, rc, el = C.engine(name, ["--init-file", str(init), "--steps", str(STEPS), "--save-steps", ",".join(map(str, save))])
    M.note(f"{name}: rc={rc} {el} s")
    ref = C.HERE / "runs" / L.DEFAULT_OUT / name / "states"
    same, diff, missing = [], [], []
    for t in old:
        a, b = ref / ("state_tau_%06d.tri2" % t), M.OUT / name / "states" / ("state_tau_%06d.tri2" % t)
        if not (a.exists() and b.exists()):
            missing.append(t)
        elif a.read_bytes() == b.read_bytes():
            same.append(t)
        else:
            diff.append(t)
    M.note(f"compare with the 100,000-step run: identical {len(same)}, different {len(diff)}, missing {len(missing)}")
    (M.OUT / "summary.json").write_text(json.dumps(
        {"engine_sha256": C.sha256(C.ENGINE), "prec_bits": C.PREC, "threads": C.THREADS, "steps": STEPS, "name": name,
         "rc": rc, "elapsed_sec": el, "init_file_sha256": C.sha256(init), "saved_steps": len(save),
         "byte_compare_with_the_100000_step_run": {"identical_steps": same, "different_steps": diff, "missing_steps": missing}},
        ensure_ascii=False, indent=1), encoding="utf-8")
    M.note("done")


if __name__ == "__main__":
    main()
