#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""N = 8: the 8x8x8 array packed completely with the stable 2x2x2 array (64 positions, all 512 cells nonzero).  2026-12-18

Instruction of Kihara-san (12/18): "最初にびっちり詰めた8x8x8をやってみては計算は多いのでτ100まで走らせては？"
Initial value (exact integers, no random numbers): T[2a+x][2b+y][2c+z] = array1[4x+2y+z] for all a, b, c in 0..3,
  array 1 = (+1,+1,+1,-1,-1,-1,+1,-1) (the array of the base-point paper).  T = (all ones 4x4x4) (x) array 1.
Expected by hand (Tri(A (x) X) = Tri(A) (x) Tri(X), Tri(all ones 4x4x4) = 64 all ones): every step multiplies by 256
  and exchanges the signs of the cells with i != k inside each 2x2x2 (period 2).  The run checks this.
Conditions: engine v0_4 without --seed-all-every-step, 512 bit, every step from 0 to 100 saved.  No division, no normalization.
Usage: python3 <this file> [steps=100]
Output: runs/n8_all_64_positions_filled_with_the_stable_2x2x2_array_to_100_steps_20261218/
"""
import json
import sys

sys.dont_write_bytecode = True
import check_n8_v0_4_vs_v0_3_stepwise_runs_20261215 as C  # noqa: E402
sys.path.insert(0, str(C.HERE.parent))
import tri_engine_io as IO  # noqa: E402

ARRAY1 = (1, 1, 1, -1, -1, -1, 1, -1)
R2, R4 = range(2), range(4)


def main():
    steps = int(sys.argv[1]) if len(sys.argv) > 1 else 100
    out = C.HERE / "runs" / "n8_all_64_positions_filled_with_the_stable_2x2x2_array_to_100_steps_20261218"
    if out.exists():
        raise SystemExit(f"{out} already exists. Move it away before running again.")
    (out / "init").mkdir(parents=True)
    C.OUT = out
    C.THREADS = 1
    cells = {(2 * a + x, 2 * b + y, 2 * c + z): ARRAY1[4 * x + 2 * y + z]
             for a in R4 for b in R4 for c in R4 for x in R2 for y in R2 for z in R2}
    assert len(cells) == 512
    init = out / "init" / "all_64_positions.tri"
    IO.write_tri_state_dec(str(init), 8, cells, prec_bits=C.PREC)
    d, rc, el = C.engine("all_64_positions", ["--init-file", str(init), "--steps", str(steps),
                                              "--save-steps", ",".join(map(str, range(steps + 1)))])
    (out / "summary.json").write_text(json.dumps(
        {"engine_sha256": C.sha256(C.ENGINE), "prec_bits": C.PREC, "steps": steps, "array": list(ARRAY1), "rc": rc,
         "elapsed_sec": el, "init_file_sha256": C.sha256(init)}, indent=1), encoding="utf-8")
    print("rc", rc, el, "s")


if __name__ == "__main__":
    main()
