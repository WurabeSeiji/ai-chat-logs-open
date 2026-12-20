#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""N = 8: the state reached after the switch (rank 1, T_ijk = a_i b_j c_k) taken as the initial value; reference, and the
same seed once more (the three neighbours of the cell (0,0,0) times 17/16).  200 steps, every step saved.  2026-12-20

Question (Kihara-san, 12/20): after the switch the state looks like a return to a highly symmetric state. If the seed is
put in once more, is the phase of the whole readable again for one wavelength of the beat, and does the state move on to
a still coarser one?
Initial value: the saved state state_tau_004000.tri2 of the run
  runs/n8_all_64_positions_filled_every_cell_times_1over2_or_1over16_..._long_run_to_40000_steps_20261220/amplitude_1over2/equal_eps_1over16_on_i_j_k
read exactly (512-bit hexadecimal mantissa times a power of two per cell, as an exact fraction).
DECLARED: the common exponent of the state file (E_DEC, one power of two shared by all 512 cells) is not carried over; the
initial value file has E_DEC 0.  This multiplies every cell by one and the same power of two.  Tri is homogeneous of degree 3,
and the runs of this morning (every cell times 1/2 or 1/16) showed that a common factor leaves every ratio between cells unchanged.
No other division, no normalization, no random numbers.
Runs (two only):
  reference_no_change                       the state as it is (control: it must stay the same in ratio)
  three_neighbours_of_cell_000_times_17over16   cells (1,0,0), (0,1,0), (0,0,1) times 17/16, the same seed as in the run that produced the state
Conditions: the same engine and settings as the run that produced the state (v0_4 without --seed-all-every-step, 512 bit, 1 thread per run).
Usage: python3 <this file> [steps=200]
Output: runs/n8_rank_1_state_after_the_switch_as_initial_value_reference_and_three_neighbours_of_cell_000_times_17over16_again_to_200_steps_20261220/
"""
import concurrent.futures, json, sys
from fractions import Fraction

sys.dont_write_bytecode = True
import check_n8_v0_4_vs_v0_3_stepwise_runs_20261215 as C  # noqa: E402
sys.path.insert(0, str(C.HERE.parent))
import tri_engine_io as IO  # noqa: E402

SRC = (C.HERE / "runs" / "n8_all_64_positions_filled_every_cell_times_1over2_or_1over16_reference_and_three_neighbours_of_cell_000_times_1_plus_eps_long_run_to_40000_steps_20261220"
       / "amplitude_1over2" / "equal_eps_1over16_on_i_j_k" / "states" / "state_tau_004000.tri2")
SEED_CELLS = ((1, 0, 0), (0, 1, 0), (0, 0, 1))
RUNS = {"reference_no_change": None, "three_neighbours_of_cell_000_times_17over16": Fraction(17, 16)}


def read_exact(path):
    """BIGEXP_HEX の状態ファイルを厳密な分数で読む（共通の指数 E_DEC は読むだけで使わない）。値 = ±0.HEX × 2^e。"""
    cells, started = {}, False
    for line in open(path, encoding="utf-8"):
        p = line.split()
        if not p or p[0].startswith("#"):
            continue
        if p[0] == "FORMAT":
            assert p[1] == "BIGEXP_HEX"; started = True; continue
        if not started:
            continue
        i, j, k, mant, e = int(p[0]), int(p[1]), int(p[2]), p[3], int(p[4])
        sign = -1 if mant.startswith("-") else 1
        digits, at = mant.lstrip("-").split("@"); assert at == "0" and digits.startswith("0.")
        h = digits[2:]
        cells[(i, j, k)] = sign * Fraction(int(h, 16), 16 ** len(h)) * Fraction(2) ** e
    assert len(cells) == 512
    return cells


def main():
    steps = int(sys.argv[1]) if len(sys.argv) > 1 else 200
    top = C.HERE / "runs" / "n8_rank_1_state_after_the_switch_as_initial_value_reference_and_three_neighbours_of_cell_000_times_17over16_again_to_200_steps_20261220"
    if top.exists():
        raise SystemExit(f"{top} already exists. Move it away before running again.")
    (top / "init").mkdir(parents=True)
    C.OUT = top; C.THREADS = 1
    base = read_exact(SRC)
    inits = {}
    for name, g in RUNS.items():
        cells = dict(base)
        if g is not None:
            for c in SEED_CELLS:
                cells[c] = cells[c] * g
        inits[name] = top / "init" / f"{name}.tri"
        IO.write_tri_state_dec(str(inits[name]), 8, cells, prec_bits=C.PREC)
    save = ",".join(map(str, range(steps + 1)))

    def one(name):
        d, rc, el = C.engine(name, ["--init-file", str(inits[name]), "--steps", str(steps), "--save-steps", save])
        print(name, "rc", rc, el, "s", flush=True)
        return {"name": name, "factor_on_the_seed_cells": str(RUNS[name]) if RUNS[name] else None, "rc": rc, "elapsed_sec": el, "init_file_sha256": C.sha256(inits[name])}

    with concurrent.futures.ThreadPoolExecutor(max_workers=2) as ex:
        runs = list(ex.map(one, RUNS))
    (top / "summary.json").write_text(json.dumps({"engine_sha256": C.sha256(C.ENGINE), "prec_bits": C.PREC, "threads_per_run": 1, "steps": steps,
        "saved_steps": "every step", "source_state": "amplitude_1over2/equal_eps_1over16_on_i_j_k/states/state_tau_004000.tri2",
        "source_state_sha256": C.sha256(SRC), "common_exponent_E_DEC_of_the_source_not_carried_over": True, "seed_cells": [list(c) for c in SEED_CELLS], "runs": runs}, indent=1), encoding="utf-8")


if __name__ == "__main__":
    main()
