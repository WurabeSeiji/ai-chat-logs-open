#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Readout from the per-step records of existing runs (no new run): the log-magnitude of the saved state,
its tripling at every step, and the difference of it between runs of different precisions.

Per step the engine records  nu(tau) = norm_log2 (log2 of the norm of the saved values, before the seed),
nu'(tau) = norm_log2_after_seed, and k(tau) = k_tri (the power of 2 taken out after Tri).  By the definition of c,

    nu(tau+1) = 3 nu'(tau) + c_tri(tau+1)/2 - k(tau+1)                                   (identity)

so a difference of nu between two runs is multiplied by 3 at every step.  The seed of rule (2a) is added in the unit
of the saved values, so its size relative to the state is  eps * 2^(-nu) * sqrt(512): it depends on nu.

A. For each run with the seed at every step (N = 8, from the table) and each pair of precisions (256/512, 512/1024):
   the first step where |nu_a - nu_b| exceeds 1e-12, 1e-9, 1e-6, 1e-3, and the slope of log2|nu_a - nu_b| per step
   between the 1e-12 and 1e-3 crossings.  (The records hold 17 digits, so smaller differences cannot be read.)
B. The range of nu over steps 1000-40000 (512 bits) and the range of the seed size relative to the norm.
C. c of one Tri at steps 10000, 20000, 30000, 40000 (512 bits): is the run still drifting ?
Output: results/<this name>_A.tsv, _B.tsv, _C.tsv and .txt
"""
import csv
import importlib.util
import math
import pathlib

HERE = pathlib.Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location(
    "prev", HERE / "readout_seed_every_step_vectors_after_the_seed_and_growth_of_differences_between_precisions_n8_20261216.py")
pv = importlib.util.module_from_spec(spec)
spec.loader.exec_module(pv)
ro = pv.ro
OUT = HERE / "results" / pathlib.Path(__file__).stem


def load(d):
    tr = {int(r["tau"]): r for r in csv.DictReader(open(d / "trajectory.tsv"), delimiter="\t")}
    sd = {int(r["tau"]): r for r in csv.DictReader(open(d / "seed_every_step.tsv"), delimiter="\t")}
    nu = {t: float(r["norm_log2"]) for t, r in tr.items()}
    nua = {t: float(r["norm_log2_after_seed"]) for t, r in sd.items()}
    k = {t: int(r["k_tri"]) for t, r in tr.items()}
    return nu, nua, k


def c_tri(nu, nua, k, t):
    return 2.0 * (nu[t] + k[t] - 3.0 * nua[t - 1])


def main():
    prun, chk = ro.PRUN, ro.CHK
    rows_a, rows_b, rows_c, txt = [], [], [], []
    for sign in ("plus", "alternating"):
        for e in pv.EPS:
            dirs = {256: prun / f"p256__{sign}__eps_{e}", 512: chk / f"{sign}__tau0_table__eps_{e}", 1024: prun / f"p1024__{sign}__eps_{e}"}
            data = {p: load(d) for p, d in dirs.items()}
            for pa, pb in ((256, 512), (512, 1024)):
                na, nb = data[pa][0], data[pb][0]
                steps = sorted(set(na) & set(nb))
                first = {}
                for th in (1e-12, 1e-9, 1e-6, 1e-3):
                    first[th] = next((t for t in steps if abs(na[t] - nb[t]) > th), None)
                slope = ""
                if first[1e-12] is not None and first[1e-3] is not None and first[1e-3] > first[1e-12]:
                    t0, t1 = first[1e-12], first[1e-3]
                    slope = f"{(math.log2(abs(na[t1] - nb[t1])) - math.log2(abs(na[t0] - nb[t0]))) / (t1 - t0):.4f}"
                rows_a.append([f"{sign} eps={e}", pa, pb] + [first[th] if first[th] is not None else "" for th in (1e-12, 1e-9, 1e-6, 1e-3)] + [slope])
            nu, nua, k = data[512]
            late = [t for t in nu if 1000 <= t <= 40000]
            lo, hi = min(nu[t] for t in late), max(nu[t] for t in late)
            eps = 1.0 / float(e.split("over")[1])
            rows_b.append([f"{sign} eps={e}", f"{lo:.6f}", f"{hi:.6f}", f"{eps * math.sqrt(512) * 2 ** (-hi):.6e}", f"{eps * math.sqrt(512) * 2 ** (-lo):.6e}",
                           f"{2 ** (hi - lo):.4f}"])
            for p in (256, 512, 1024):
                nu, nua, k = data[p]
                rows_c.append([f"{sign} eps={e}", p] + [f"{c_tri(nu, nua, k, t):+.9f}" for t in (10000, 20000, 30000, 40000) if t in nu and t - 1 in nua])
    pv.write(str(OUT) + "_A", ["run", "precision_a", "precision_b", "first_step_diff_nu_above_1e-12", "above_1e-9", "above_1e-6", "above_1e-3",
                               "slope_log2_diff_nu_per_step"], rows_a)
    pv.write(str(OUT) + "_B", ["run_512bit", "nu_min_steps_1000_40000", "nu_max", "seed_norm_over_state_norm_min", "seed_norm_over_state_norm_max",
                               "max_over_min"], rows_b)
    pv.write(str(OUT) + "_C", ["run", "precision", "c_tri_step_10000", "c_tri_step_20000", "c_tri_step_30000", "c_tri_step_40000"], rows_c)
    for name, rows in (("A", rows_a), ("B", rows_b), ("C", rows_c)):
        print(name)
        for r in rows:
            print("  ", *r, sep="\t")


if __name__ == "__main__":
    main()
