#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""N = 8, no seed: the 8 stable period-2 sign arrays of the 2x2x2 system, placed on the 8 cells where the runs
with one seed settled, 40000 steps.  2026-12-16

Instruction of Kihara-san (12/16):
  "この初期値でN=８にタネなしで追加のタネもなしで長期走行τ40000させてみれますか"
  "結果と同じ状態にするんですが？つまり2x2を置くんですよ？"
  "結果の場合に落ち着いた場所も決まってましたよね　そのパターンを網羅するだけですよ？"

Initial values (no random numbers, exact integers +-1):
  cells: index i and index k in one pair P out of {2,3}, {4,5}, {6,7}; index j in the pair {0,1}
         (the 8 cells of the degenerate states: seed 1 settled on P = {6,7}, seed 2 on P = {2,3};
          {4,5} is the third pair of the same kind, paper of 2026-12-16, section 4.4 and appendix A);
  values: the 8 sign arrays with cells +-1 that Tri sends to a sign array of period 2 with sum 0 and flipped cells
          1,3,4,6 (class with multipliers (9, 1 x 7) of
          check_all_256_sign_arrays_2x2x2_equal_magnitude_tri_orbits_and_stability_exact_integers_20261216.py);
          local cell (a, b, c) goes to (P[a], b, P[c]); the other 504 cells are 0.
  3 places x 8 arrays = 24 runs.
Conditions: engine v0_4 without --seed-all-every-step (no seed at all), 512 bit, 40000 steps, saved steps as in the
  no-seed controls of 12/15.  No division, no normalization.
Usage: python3 <this file> [steps=40000]
Output: runs/n8_period_2_sign_arrays_placed_on_the_8_cells_of_the_degenerate_states_no_seed_to_40000_20261216/
"""
import concurrent.futures
import itertools
import json
import sys
import time

sys.dont_write_bytecode = True
import check_n8_v0_4_vs_v0_3_stepwise_runs_20261215 as C  # noqa: E402  (engine, precision, saved steps)
sys.path.insert(0, str(C.HERE.parent))
import tri_engine_io as IO  # noqa: E402

OUT = C.HERE / "runs" / "n8_period_2_sign_arrays_placed_on_the_8_cells_of_the_degenerate_states_no_seed_to_40000_20261216"
PAIRS = {"ik_23__j_01": (2, 3), "ik_45__j_01": (4, 5), "ik_67__j_01": (6, 7)}
R2 = range(2)


def tri(T):
    return [[[sum(T[i][p][q] * T[q][j][r] * T[r][p][k] for p in R2 for q in R2 for r in R2)
              for k in R2] for j in R2] for i in R2]


def stable_period_2_arrays():
    found = []
    for s in itertools.product((1, -1), repeat=8):
        T = [[[s[4 * i + 2 * j + k] for k in R2] for j in R2] for i in R2]
        f1 = [v for a in tri(T) for b in a for v in b]
        if len(set(abs(v) for v in f1)) != 1 or f1[0] == 0 or sum(s) != 0:
            continue
        if "".join("x" if (x > 0) != (y > 0) else "." for x, y in zip(s, f1)) == ".x.xx.x.":
            found.append(s)
    return found


def note(msg):
    line = time.strftime("%Y-%m-%d %H:%M:%S ") + msg
    print(line, flush=True)
    with open(OUT / "progress.txt", "a", encoding="utf-8") as f:
        f.write(line + "\n")


def run_one(place, P, n, s, steps):
    name = f"{place}__array_{n}"
    init = OUT / "init" / f"{name}.tri"
    IO.write_tri_state_dec(str(init), 8, {(P[a], b, P[c]): s[4 * a + 2 * b + c] for a in R2 for b in R2 for c in R2},
                           prec_bits=C.PREC)
    save = [x for x in sorted(set(C.SAVE1) | set(C.SAVE2) | set(range(5000, 40001, 500)) | {39999}) if x <= steps]
    d, rc, el = C.engine(name, ["--init-file", str(init), "--steps", str(steps), "--save-steps", ",".join(map(str, save))])
    return {"name": name, "place": place, "pair_ik": list(P), "pair_j": [0, 1], "array": list(s), "steps": steps,
            "rc": rc, "elapsed_sec": el, "init_file_sha256": C.sha256(init)}


def main():
    steps = int(sys.argv[1]) if len(sys.argv) > 1 else 40000
    if OUT.exists():
        raise SystemExit(f"{OUT} already exists. Move it away before running again.")
    (OUT / "init").mkdir(parents=True)
    C.OUT = OUT
    C.THREADS = 2
    arrays = stable_period_2_arrays()
    assert len(arrays) == 8, len(arrays)
    note(f"start: engine sha256={C.sha256(C.ENGINE)} steps={steps} prec={C.PREC} threads per run={C.THREADS} runs={len(PAIRS) * len(arrays)}")
    results = []
    with concurrent.futures.ThreadPoolExecutor(max_workers=5) as ex:
        futs = [ex.submit(run_one, place, P, n, s, steps) for place, P in PAIRS.items() for n, s in enumerate(arrays, 1)]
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
