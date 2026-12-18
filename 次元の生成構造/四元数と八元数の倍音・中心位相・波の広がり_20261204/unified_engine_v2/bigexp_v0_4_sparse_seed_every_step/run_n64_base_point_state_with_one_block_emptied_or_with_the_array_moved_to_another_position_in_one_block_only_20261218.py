#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""N = 64: the base-point state with ONE block emptied, or with the array moved to another position in ONE block.
2026-12-18

Instruction of Kihara-san (12/18): "一区画だけからにする　一区画だけ　位置を変える　はどんな結果になりますかね？" ... "実行してください".

Background (same as the N = 64 run of 12/16, place ik_67__j_01, array 1): in every block (I, J, K) the array
  (+1,+1,+1,-1,-1,-1,+1,-1) on the inner cells i, k in {6,7}, j in {0,1}.
Change, in the block (0, 0, 0) only (exact integers, no random numbers), made once in the initial value:
  block_000_emptied:                 the 8 cells of that block are 0 (4088 nonzero cells).
  block_000_array_moved_to_ik_23:    the same array, on the inner cells i, k in {2,3}, j in {0,1} of that block;
                                     the cells i, k in {6,7} of that block are 0 (4096 nonzero cells, 8 of them moved).
Derived before the run (to be compared with the run):
  emptied: the state is (all ones minus one cell) x (content), a direct product; after one step the block values are
    512, 504, 497, 490 for blocks sharing 0, 1, 2, 3 block numbers with (0,0,0) (times the content, times 4).
  moved: no term of Tri mixes the moved cells with the background (no shared inner index i, k); the background moves
    as in "emptied", the moved 8 cells move as an isolated 2x2x2 array (factor 4 per step at magnitude 1).
Conditions: engine v0_4 without --seed-all-every-step, 512 bit.  No division, no normalization.
Usage: python3 <this file> [steps=5000]
Output: runs/n64_base_point_state_with_one_block_emptied_or_array_moved_in_one_block_only_20261218/
"""
import concurrent.futures
import json
import sys
import time

sys.dont_write_bytecode = True
import check_n8_v0_4_vs_v0_3_stepwise_runs_20261215 as C  # noqa: E402  (engine, precision, saved steps)
sys.path.insert(0, str(C.HERE.parent))
import tri_engine_io as IO  # noqa: E402

OUT = C.HERE / "runs" / "n64_base_point_state_with_one_block_emptied_or_array_moved_in_one_block_only_20261218"
P, P2 = (6, 7), (2, 3)
ARRAY1 = (1, 1, 1, -1, -1, -1, 1, -1)
R2, R8 = range(2), range(8)


def note(msg):
    line = time.strftime("%Y-%m-%d %H:%M:%S ") + msg
    print(line, flush=True)
    with open(OUT / "progress.txt", "a", encoding="utf-8") as f:
        f.write(line + "\n")


def background_without_block_000():
    return {(8 * I + P[a], 8 * J + b, 8 * K + P[c]): ARRAY1[4 * a + 2 * b + c]
            for I in R8 for J in R8 for K in R8 for a in R2 for b in R2 for c in R2 if (I, J, K) != (0, 0, 0)}


def cases():
    emptied = background_without_block_000()
    moved = dict(emptied)
    moved.update({(P2[a], b, P2[c]): ARRAY1[4 * a + 2 * b + c] for a in R2 for b in R2 for c in R2})
    assert len(emptied) == 4088 and len(moved) == 4096
    return [("block_000_emptied", {"kind": "emptied"}, emptied),
            ("block_000_array_moved_to_ik_23", {"kind": "moved", "pair_ik_in_block_000": list(P2)}, moved)]


def run_one(name, info, cells, steps):
    init = OUT / "init" / f"{name}.tri"
    IO.write_tri_state_dec(str(init), 64, cells, prec_bits=C.PREC)
    save = [x for x in sorted(set(C.SAVE1) | set(C.SAVE2) | set(range(3, 10))) if x <= steps]
    d, rc, el = C.engine(name, ["--init-file", str(init), "--steps", str(steps), "--save-steps", ",".join(map(str, save))])
    return dict(info, name=name, steps=steps, rc=rc, elapsed_sec=el, init_file_sha256=C.sha256(init))


def main():
    steps = int(sys.argv[1]) if len(sys.argv) > 1 else 5000
    if OUT.exists():
        raise SystemExit(f"{OUT} already exists. Move it away before running again.")
    (OUT / "init").mkdir(parents=True)
    C.OUT = OUT
    C.THREADS = 2
    todo = cases()
    note(f"start: engine sha256={C.sha256(C.ENGINE)} steps={steps} prec={C.PREC} threads per run={C.THREADS} runs={len(todo)}")
    results = []
    with concurrent.futures.ThreadPoolExecutor(max_workers=2) as ex:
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
