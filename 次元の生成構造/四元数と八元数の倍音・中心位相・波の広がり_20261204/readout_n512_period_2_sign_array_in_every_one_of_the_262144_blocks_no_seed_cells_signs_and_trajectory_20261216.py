#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Readout of the N = 512 run of
unified_engine_v2/bigexp_v0_4_sparse_seed_every_step/run_n512_period_2_sign_array_placed_on_the_8_cells_in_every_one_of_the_262144_blocks_no_seed_first_10_steps_20261216.py
and of its continuations (every folder of the run that has a trajectory.tsv is read as one line).
(N = 512, no seed, the representative stable period-2 sign array on the 8 cells of the degenerate states in every
one of the 262144 blocks, 512 bit).  Index = 8 * block + inner index.

Per run, from trajectory.tsv (every step) and the saved states (text of the files, nothing is rounded here):
  - number of nonzero cells: smallest and largest over all steps;
  - k_tri and norm_log2 of the stored values: the different values that occur at tau >= 1, and
    c(tau) = L(tau) - 3 L(tau-1) with L = norm_log2 + (exponent E), E taken from the saved states at the
    consecutive saved steps where both tau-1 and tau are saved (E(tau) - 3 E(tau-1) is taken as exact integers
    first, then the difference of norm_log2 is added);
  - at every saved step: are the nonzero cells the 2097152 cells of the start, are their stored magnitudes identical
    as text, and is the sign pattern equal to the start (even tau) or to Tri(start) (odd tau).
Output: results/<this name>.tsv (one line per run) and .txt (summary)
"""
import json
import pathlib
import sys

sys.set_int_max_str_digits(0)   # the exponent E has thousands of digits

HERE = pathlib.Path(__file__).resolve().parent
RUNS = (HERE / "unified_engine_v2" / "bigexp_v0_4_sparse_seed_every_step" / "runs"
        / "n512_period_2_sign_array_placed_on_the_8_cells_in_every_one_of_the_262144_blocks_no_seed_20261216")
R2 = range(2)


def tri(T):
    return [[[sum(T[i][p][q] * T[q][j][r] * T[r][p][k] for p in R2 for q in R2 for r in R2)
              for k in R2] for j in R2] for i in R2]


def read_state(p):
    E, cells = None, {}
    for ln in p.read_text(encoding="utf-8").splitlines():
        if ln.startswith("E_DEC"):
            E = int(ln.split()[1])
        parts = ln.split()
        if len(parts) >= 4 and parts[0].isdigit():
            tok = parts[3]
            cells[tuple(map(int, parts[:3]))] = (-1 if tok.startswith("-") else 1, tok.lstrip("-") + " " + " ".join(parts[4:]))
    return E, cells


def read_tsv(p):
    with open(p, encoding="utf-8") as f:
        head = f.readline().rstrip("\n").split("\t")
        return [dict(zip(head, ln.rstrip("\n").split("\t"))) for ln in f if ln.strip()]


def main():
    parts = sorted(d.name for d in RUNS.iterdir() if (d / "trajectory.tsv").exists())
    summ = {"runs": [{"name": n, "pair_ik": [6, 7], "array": [1, 1, 1, -1, -1, -1, 1, -1]} for n in parts],
            "all_completed": all((RUNS / n / "E_final.txt").exists() for n in parts), "steps": "see the column steps", "prec_bits": 512}
    rows, txt = [], []
    head = ["run", "pair_ik", "array", "steps", "nz_min", "nz_max", "k_tri_values_tau>=1", "norm_log2_values_tau>=1",
            "saved_states", "states_on_the_2097152_start_cells", "states_with_identical_magnitudes", "states_with_expected_signs",
            "c_values_at_consecutive_saved_steps", "E_bitlen_at_last_step"]
    for r in summ["runs"]:
        d = RUNS / r["name"]
        traj = read_tsv(d / "trajectory.tsv")
        nz = [int(t["nz"]) for t in traj]
        later = [t for t in traj if int(t["tau"]) >= 1]
        P, s = r["pair_ik"], r["array"]
        T0 = [[[s[4 * a + 2 * b + c] for c in R2] for b in R2] for a in R2]
        T1 = tri(T0)
        R64 = range(64)
        want = {n: {(8 * I + P[a], 8 * J + b, 8 * K + P[c]): (1 if T[a][b][c] > 0 else -1)
                    for I in R64 for J in R64 for K in R64 for a in R2 for b in R2 for c in R2} for n, T in ((0, T0), (1, T1))}
        states = sorted((d / "states").glob("state_tau_*.tri2"))
        on8 = same_mag = signs_ok = 0
        L = {}
        nl = {int(t["tau"]): float(t["norm_log2"]) for t in traj}
        for p in states:
            tau = int(p.stem.split("_")[-1])
            E, cells = read_state(p)
            on8 += set(cells) == set(want[0])
            same_mag += len(set(m for _, m in cells.values())) == 1
            signs_ok += {k: v[0] for k, v in cells.items()} == want[tau % 2]
            L[tau] = (E, nl[tau])
        cvals = sorted(set(f"{(L[t][0] - 3 * L[t - 1][0]) + (L[t][1] - 3 * L[t - 1][1]):.12g}" for t in L if t - 1 in L and t >= 2))
        rows.append([r["name"], "{%d,%d}" % tuple(P), " ".join(f"{v:+d}" for v in s), f"{traj[0]['tau']}..{traj[-1]['tau']}", min(nz), max(nz),
                     ",".join(sorted(set(t["k_tri"] for t in later))), ",".join(sorted(set(t["norm_log2"] for t in later))),
                     len(states), on8, same_mag, signs_ok, ",".join(cvals), traj[-1]["E_bitlen"]])
    out = HERE / "results" / pathlib.Path(__file__).stem
    out.with_suffix(".tsv").write_text("\n".join("\t".join(map(str, x)) for x in [head] + rows) + "\n", encoding="utf-8")
    txt.append(f"parts: {len(rows)}; all completed: {summ['all_completed']}; {summ['prec_bits']} bit; no seed")
    for i, h in enumerate(head[3:], 3):
        txt.append(f"{h}: values over the parts of the run = {sorted(set(str(x[i]) for x in rows))}")
    out.with_suffix(".txt").write_text("\n".join(txt) + "\n", encoding="utf-8")
    print("\n".join(txt))


if __name__ == "__main__":
    main()
