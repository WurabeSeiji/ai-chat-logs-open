#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""c, pair shares and the number of large cells computed from the three vectors of the product states (2026-12-16).

Purpose
  The states with the seed at every step become a product of three vectors a_i b_j c_k (section 4.6 of the draft).
  For such a state one Tri step gives (b.b)(a.c)^2 a_i b_j c_k, so
      c = log2[(a.c)^4 / (|a|^4 |c|^4)] = 4 log2|cos(angle between a and c)|.
  This program takes the vectors that the readout of 2026-12-15 wrote and checks, with the numbers of the runs,
  (1) N = 8 : c from the formula against the c of one Tri step of the run at the last step (s = 40000),
  (2) N = 64: c from the formula, the shares of the index pairs, and the number of cells within 8 bits of the largest
              cell, against the values read from the saved states (figures 7-1, 7-2, 7-3).

Inputs (written by readout_seed_every_step_singular_values_of_the_three_unfoldings_n8_n64_20261215.py and the plots)
  results/readout_..._20261215_n8_first_vectors.tsv                         N = 8 : 8 components of the vectors i, j, k
  the run folders (trajectory.tsv, seed_every_step.tsv, per_step.tsv)       N = 8 : c of one Tri step at the last step
  results/readout_..._20261215_n64_first_vector_in_the_4_dimensional_space.tsv  N = 64: 4 coefficients for i, j, k
  results/readout_..._20261215.tsv                                           share of the 2nd singular value
  results/paper_seed_every_step_figures_20261215/fig7_1_n64_c.tsv, fig7_2_n64_large_cells.tsv, fig7_3_n64_pair_fractions.tsv

The vectors are read in double precision (the readout divides by the largest cell), so the comparison is good to
about 1e-12 in the vectors.  The state saved at step s is the state before the seed of that step is added; the c of
the run is measured from the state after the seed, so a difference of the order of the seed is expected.
No random numbers.  No fitting.

Output: results/readout_seed_every_step_c_and_pair_shares_from_the_three_vectors_n8_n64_20261216.tsv / .txt
Usage:  python3 readout_seed_every_step_c_and_pair_shares_from_the_three_vectors_n8_n64_20261216.py
"""
import csv
import math
import pathlib

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
RES = HERE / "results"
BASE = RES / "readout_seed_every_step_singular_values_of_the_three_unfoldings_n8_n64_20261215"
FIG = RES / "paper_seed_every_step_figures_20261215"
OUT = RES / "readout_seed_every_step_c_and_pair_shares_from_the_three_vectors_n8_n64_20261216"


def rows_of(path):
    with open(path, encoding="utf-8") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def c_from(a, c):
    cos = float(np.dot(a, c) / math.sqrt(np.dot(a, a) * np.dot(c, c)))
    return 4.0 * math.log2(abs(cos)) if cos != 0 else float("-inf"), cos


def main():
    sv = rows_of(str(BASE) + ".tsv")
    s2 = {(r["run"], r["precision_bits"], r["step"], r["unfolding"]): float(r["share_s2"]) for r in sv}
    out = []

    # ---------------------------------------------------------------- N = 8
    # The vectors are the 8 components of the first singular vector of each unfolding (file ..._n8_first_vectors.tsv).
    # The c of the run is read from the run folder itself:
    #   v0_4 runs : trajectory.tsv (norm_log2 = log2 of the norm, k_tri) and seed_every_step.tsv (norm after the seed)
    #               c = 2 * (norm_log2(last) + k_tri(last) - 3 * norm_log2_after_seed(last - 1))
    #   v0_3 runs : per_step.tsv, column c_tri of the last row
    import importlib.util
    spec = importlib.util.spec_from_file_location(
        "readout", HERE / "readout_seed_every_step_singular_values_of_the_three_unfoldings_n8_n64_20261215.py")
    ro = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(ro)
    folder = {(lab, str(prec)): d for lab, n, prec, d, steps in ro.RUNS if n == 8}

    def c_of_run(d):
        if (d / "per_step.tsv").exists():
            last = rows_of(d / "per_step.tsv")[-1]
            return float(last["c_tri"])
        tr = rows_of(d / "trajectory.tsv")
        se = rows_of(d / "seed_every_step.tsv")
        assert int(tr[-1]["tau"]) == int(se[-1]["tau"]) + 1
        return 2.0 * (float(tr[-1]["norm_log2"]) + int(tr[-1]["k_tri"]) - 3.0 * float(se[-1]["norm_log2_after_seed"]))

    for r in rows_of(str(BASE) + "_n8_first_vectors.tsv"):
        if r["step"] != "40000" or "every step" not in r["run"]:
            continue
        a = np.array([float(x) for x in r["vector_i_components_0_to_7"].split()])
        c = np.array([float(x) for x in r["vector_k_components_0_to_7"].split()])
        cf, cos = c_from(a, c)
        crun = c_of_run(folder[(r["run"], r["precision_bits"])])
        second = s2.get((r["run"], r["precision_bits"], "40000", "i"), float("nan"))
        out.append(["N=8", r["run"], r["precision_bits"], "40000", f"{second:.3e}", f"{cos:.12f}", f"{cf:.9f}",
                    f"{crun:.12f}", f"{cf - crun:.3e}", "", "", "", ""])

    # ---------------------------------------------------------------- N = 64
    e0 = np.zeros(8); e0[0] = 1.0
    u = np.ones(8); u[0] = 0.0; u /= math.sqrt(7.0)
    basis = np.stack([np.kron(e0, e0), np.kron(e0, u), np.kron(u, e0), np.kron(u, u)])   # index = 8A + a
    c64 = {}
    for r in rows_of(FIG / "fig7_1_n64_c.tsv"):
        c64[(r["run"], r["step"])] = r
    cells = {(r["run"], r["step"]): r for r in rows_of(FIG / "fig7_2_n64_large_cells.tsv")}
    pairs = {(r["run"], r["step"]): r for r in rows_of(FIG / "fig7_3_n64_pair_fractions.tsv")}
    figname = {"plus": "+eps at every step, eps = 1/10000", "alternating": "+eps/-eps alternating, eps = 1/10000"}
    for r in rows_of(str(BASE) + "_n64_first_vector_in_the_4_dimensional_space.tsv"):
        if "every step" not in r["run"] or int(r["step"]) < 30:
            continue
        sign = "plus" if " plus " in r["run"] else "alternating"
        co = {x: np.array([float(r[f"{x}_{n}"]) for n in ("e0e0", "e0u", "ue0", "uu")]) for x in "ijk"}
        cf, cos = c_from(co["i"], co["k"])                       # the 4 basis vectors are orthonormal
        vec = {x: co[x] @ basis for x in "ijk"}                  # 64 components each
        # share of the pair {0,1} of the inner index a and of the outer index A, for the index i
        v = vec["i"].reshape(8, 8) ** 2                           # [A, a]
        inner01 = float(v[:, 0:2].sum() / v.sum())
        outer01 = float(v[0:2, :].sum() / v.sum())
        prod = np.abs(np.einsum("i,j,k->ijk", vec["i"], vec["j"], vec["k"]))
        large = int(np.sum(prod >= prod.max() / 256.0))
        fr = figname[sign]
        st = r["step"]
        crun = c64.get((fr, str(int(st) + 1)), {}).get("c_one_tri_step", "")
        second = s2.get((r["run"], r["precision_bits"], st, "i"), float("nan"))
        out.append(["N=64", r["run"], r["precision_bits"], st, f"{second:.3e}", f"{cos:.12f}", f"{cf:.9f}",
                    f"{float(crun):.9f}" if crun else "", f"{cf - float(crun):.3e}" if crun else "",
                    f"{inner01:.12f} / {pairs[(fr, st)]['fin_01'][:14]}", f"{outer01:.12f} / {pairs[(fr, st)]['fout_01'][:14]}",
                    f"{large} / {cells[(fr, st)]['cells_within_8bits']}",
                    " ".join(f"{int(np.sum(np.abs(vec[x]) >= np.abs(vec[x]).max() / 256.0))}" for x in "ijk")])

    head = ["size", "run", "precision_bits", "step", "share_s2_unfolding_i", "cos_of_a_and_c", "c_from_formula",
            "c_one_tri_step_of_the_run", "formula_minus_run", "inner_pair01_share_formula / state",
            "outer_pair01_share_formula / state", "cells_within_8bits_formula / state",
            "components_within_8bits_of_largest_in_vector_i_j_k"]
    for ext, sep in ((".tsv", "\t"), (".txt", "  |  ")):
        with open(str(OUT) + ext, "w", encoding="utf-8") as f:
            f.write(sep.join(head) + "\n")
            for r in out:
                f.write(sep.join(str(x) for x in r) + "\n")
    for r in out:
        print(*r, sep="\t")


if __name__ == "__main__":
    main()
