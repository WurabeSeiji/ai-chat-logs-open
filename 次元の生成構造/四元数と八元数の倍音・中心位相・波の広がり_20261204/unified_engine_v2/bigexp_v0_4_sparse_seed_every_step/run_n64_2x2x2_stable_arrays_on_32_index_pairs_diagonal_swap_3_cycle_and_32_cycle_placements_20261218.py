#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""N = 64: the stable 2x2x2 array placed on the 32 index pairs, so that every value of every index is used once.  2026-12-18

Idea of Kihara-san (12/18): arrays that share no axis are independent systems, so there should be a staggered pattern
that fills the 64x64x64 space with 2x2x2 arrays without bias on any axis.  Instruction: "実行してください".

Tri(T)_ijk = sum_pqr T_ipq T_qjr T_rpk: the first and third indices (i, q, r, k) run in one set, the second (p, j) in another.
The 64 values of an index are split into 32 pairs {2a, 2a+1}, a = 0..31.  For each a one 2x2x2 array (array 1 of the
base point, (+1,+1,+1,-1,-1,-1,+1,-1)) is placed on
    i in pair a,  j in pair a,  k in pair sigma(a)        (256 cells, exact integers, no random numbers)
  diagonal        sigma(a) = a                                 (32 arrays sharing no first/third index value)
  swap            sigma(a) = a xor 1                           (pairs exchanged two by two: the staggered pattern)
  three_cycle     sigma = (0 1 2)(3 4 5)...(27 28 29), sigma(30) = 30, sigma(31) = 31   (32 is not a multiple of 3)
  cycle_of_32     sigma(a) = a + 1 mod 32
Expected from the formula (to be checked by the runs): one step moves the array at (a, sigma(a)) to (a, sigma^3(a)).
Result of the first four runs (j in pair a): three_cycle and cycle_of_32 become 0 at step 1 except the two diagonal
arrays, because T_ipq and T_rpk share the second index p as well; with j tied to the pair of i the loop closes only when
sigma^2 = identity.  Added after that (run with the 3rd argument), j common inside a cycle:
  three_cycle__j_common_in_each_cycle   j in the pair 3*(a//3) (pairs 30, 31: j in pair a)
  cycle_of_32__j_in_pair_0              j in pair 0 for all a
Long run (instruction of Kihara-san 12/18: same number of steps and same saved steps as the earlier experiments):
  python3 <this file> 40000 n64_2x2x2_stable_arrays_on_32_index_pairs_diagonal_and_swap_to_40000_20261218 diagonal,swap
Conditions: engine v0_4 without --seed-all-every-step, 512 bit.  No division, no normalization.
Usage: python3 <this file> [steps=5000] [name of the output folder under runs/] [run names, comma separated]
Output: runs/n64_2x2x2_stable_arrays_on_32_index_pairs_diagonal_swap_3_cycle_and_32_cycle_20261218/
"""
import concurrent.futures
import json
import sys
import time

sys.dont_write_bytecode = True
import check_n8_v0_4_vs_v0_3_stepwise_runs_20261215 as C  # noqa: E402  (engine, precision, saved steps)
sys.path.insert(0, str(C.HERE.parent))
import tri_engine_io as IO  # noqa: E402

DEFAULT_OUT = "n64_2x2x2_stable_arrays_on_32_index_pairs_diagonal_swap_3_cycle_and_32_cycle_20261218"
ARRAY1 = (1, 1, 1, -1, -1, -1, 1, -1)
R2 = range(2)


def three_cycle(a):
    return a if a >= 30 else 3 * (a // 3) + (a % 3 + 1) % 3


SIGMA = {"diagonal": lambda a: a, "swap": lambda a: a ^ 1, "three_cycle": three_cycle, "cycle_of_32": lambda a: (a + 1) % 32,
         "three_cycle__j_common_in_each_cycle": three_cycle, "cycle_of_32__j_in_pair_0": lambda a: (a + 1) % 32}
JPAIR = {"three_cycle__j_common_in_each_cycle": lambda a: a if a >= 30 else 3 * (a // 3), "cycle_of_32__j_in_pair_0": lambda a: 0}
FIRST_FOUR = ["diagonal", "swap", "three_cycle", "cycle_of_32"]
OUT = None


def note(msg):
    line = time.strftime("%Y-%m-%d %H:%M:%S ") + msg
    print(line, flush=True)
    with open(OUT / "progress.txt", "a", encoding="utf-8") as f:
        f.write(line + "\n")


def cells_for(place):
    s = SIGMA[place]
    assert sorted(s(a) for a in range(32)) == list(range(32))
    jp = JPAIR.get(place, lambda a: a)
    cells = {(2 * a + x, 2 * jp(a) + y, 2 * s(a) + z): ARRAY1[4 * x + 2 * y + z] for a in range(32) for x in R2 for y in R2 for z in R2}
    assert len(cells) == 256
    return cells


def run_one(place, steps):
    init = OUT / "init" / f"{place}.tri"
    IO.write_tri_state_dec(str(init), 64, cells_for(place), prec_bits=C.PREC)
    if steps > 5000:   # long run: exactly the saved steps of the N = 8 runs to 40000 of 12/16 (same steps, for the figures)
        save = [x for x in sorted(set(C.SAVE1) | set(C.SAVE2) | set(range(5000, 40001, 500)) | {39999}) if x <= steps]
    else:
        save = [x for x in sorted(set(C.SAVE1) | set(C.SAVE2) | set(range(3, 30))) if x <= steps]
    d, rc, el = C.engine(place, ["--init-file", str(init), "--steps", str(steps), "--save-steps", ",".join(map(str, save))])
    return {"name": place, "sigma": [SIGMA[place](a) for a in range(32)], "j_pair": [JPAIR.get(place, lambda a: a)(a) for a in range(32)], "steps": steps, "rc": rc, "elapsed_sec": el,
            "init_file_sha256": C.sha256(init)}


def main():
    global OUT
    steps = int(sys.argv[1]) if len(sys.argv) > 1 else 5000
    OUT = C.HERE / "runs" / (sys.argv[2] if len(sys.argv) > 2 else DEFAULT_OUT)
    if OUT.exists():
        raise SystemExit(f"{OUT} already exists. Move it away before running again.")
    (OUT / "init").mkdir(parents=True)
    C.OUT = OUT
    C.THREADS = 1
    todo = sys.argv[3].split(",") if len(sys.argv) > 3 else FIRST_FOUR
    note(f"start: engine sha256={C.sha256(C.ENGINE)} steps={steps} prec={C.PREC} threads per run={C.THREADS} runs={len(todo)}")
    results = []
    with concurrent.futures.ThreadPoolExecutor(max_workers=1) as ex:
        futs = [ex.submit(run_one, place, steps) for place in todo]
        for f in concurrent.futures.as_completed(futs):
            r = f.result()
            results.append(r)
            note(f"{r['name']}: rc={r['rc']} {r['elapsed_sec']} s")
    (OUT / "summary.json").write_text(json.dumps(
        {"engine_sha256": C.sha256(C.ENGINE), "prec_bits": C.PREC, "threads_per_run": C.THREADS, "steps": steps,
         "array": list(ARRAY1), "all_completed": all(r["rc"] == 0 for r in results), "runs": results}, ensure_ascii=False, indent=1), encoding="utf-8")
    note("done")


if __name__ == "__main__":
    main()
