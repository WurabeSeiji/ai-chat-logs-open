#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Two readouts on saved states, no new runs (2026-12-16).  N = 8.

Readout A: the three vectors after the seed is added.
  The readout of 2026-12-15 took the vectors from the saved state x(s) (before the seed of step s).
  The c of a run is measured on the state after the seed, x'(s) = x(s) + sigma*eps on every cell.
  Here, for the saved state at s = 40000 of every run with the seed at every step:
    x' = x + sigma*eps (sigma: plus +1, minus -1, alternating +1 because s = 40000 is even; eps in the unit of the
    saved values, as the engine does),
    c_direct  = log2 sum Tri(x')^2 - 3 log2 sum x'^2   (Tri computed here in double precision),
    c_formula = 4 log2 |cos(angle between the first singular vectors of the unfoldings i and k of x')|.
  The same two numbers are given for x itself (no seed added).  If the state is a product of three vectors the
  formula and the direct value must agree; the difference between "x" and "x'" shows what the seed changes.

Readout B: growth of the difference between the runs of different precision.
  For the same run at 256, 512 and 1024 bits, at every saved step s:
    d(s) = log2 sum_cells ( x_a / |x_a| - x_b / |x_b| )^2 ,  |x| = sqrt(sum of squares), in multi-precision.
  d grows from about -2*precision.  The slope of d/2 (bits per step) is given between the first saved step where
  d/2 > -(precision - 16) and the last saved step where d/2 < -40.  For comparison: log2(3) = 1.585,
  log2(25/9) = 1.474, log2(5/3) = 0.737.
No random numbers.  No fitting (two-point slopes; all values are written out).

Output: results/<this name>_A.tsv/.txt and _B.tsv/.txt
"""
import math
import pathlib
import sys

import mpmath
import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE / "unified_engine_v2" / "bigexp_v0_3_sparse_fullsave"))
sys.path.insert(0, str(HERE / "unified_engine_v2" / "bigexp_v0_1"))
sys.path.insert(0, str(HERE / "unified_engine_v2"))
import importlib.util  # noqa: E402

spec = importlib.util.spec_from_file_location(
    "readout", HERE / "readout_seed_every_step_singular_values_of_the_three_unfoldings_n8_n64_20261215.py")
ro = importlib.util.module_from_spec(spec)
spec.loader.exec_module(ro)
tbio = ro.tbio
OUT = HERE / "results" / pathlib.Path(__file__).stem
EPS = {"1over10000": (1, 10000), "1over640000": (1, 640000), "1over40960000": (1, 40960000)}


def state_path(d, tau):
    return d / "states" / f"state_tau_{tau:06d}.tri2"


def load_mp(path, prec):
    ents = tbio.load_bigexp_state_mpmath(str(path), prec_bits=prec + 128)["entries"]
    with mpmath.workprec(prec + 128):
        return {k: mpmath.ldexp(m, e) for k, (m, e) in ents.items()}


def tri(t):
    return np.einsum("ipq,qjr,rpk->ijk", t, t, t, optimize=True)


def numbers(t):
    c_direct = math.log2(float(np.sum(tri(t) ** 2))) - 3.0 * math.log2(float(np.sum(t ** 2)))
    vec = []
    s2 = None
    for perm in ((0, 1, 2), (2, 0, 1)):
        u, s, _ = np.linalg.svd(np.transpose(t, perm).reshape(8, 64), full_matrices=False)
        vec.append(u[:, 0])
        if s2 is None:
            s2 = float(s[1] ** 2 / np.sum(s ** 2))
    cos = abs(float(np.dot(vec[0], vec[1])))
    return c_direct, 4.0 * math.log2(cos), cos, s2


def readout_a():
    rows = []
    for label, n, prec, d, steps in ro.RUNS:
        if n != 8 or "every step" not in label:
            continue
        last = max(int(p.stem.split("_")[-1]) for p in (d / "states").glob("state_tau_*.tri2"))
        vals = load_mp(state_path(d, last), prec)
        num, den = EPS[label.split("eps=")[1]]
        sigma = -1 if " minus " in label else 1
        with mpmath.workprec(prec + 128):
            big = max(abs(v) for v in vals.values())
            eps = mpmath.mpf(num) / den
            x = np.zeros((8, 8, 8))
            xs = np.zeros((8, 8, 8))
            for i in range(8):
                for j in range(8):
                    for k in range(8):
                        v = vals.get((i, j, k), mpmath.mpf(0))
                        x[i, j, k] = float(v / big)
                        xs[i, j, k] = float((v + sigma * eps) / big)
            largest = float(big)
        a = numbers(x)
        b = numbers(xs)
        rows.append([label, prec, last, f"{largest:.6f}", f"{a[3]:.3e}", f"{a[0]:.12f}", f"{a[1]:.12f}", f"{a[1] - a[0]:.3e}",
                     f"{b[3]:.3e}", f"{b[0]:.12f}", f"{b[1]:.12f}", f"{b[1] - b[0]:.3e}"])
        print(*rows[-1], sep="\t", flush=True)
    head = ["run", "precision_bits", "saved_step_tau", "largest_saved_value", "x_share_s2", "x_c_direct", "x_c_formula",
            "x_formula_minus_direct", "xseed_share_s2", "xseed_c_direct", "xseed_c_formula", "xseed_formula_minus_direct"]
    write(str(OUT) + "_A", head, rows)


def readout_b():
    v03 = ro.V03
    prun = ro.PRUN
    chk = ro.CHK
    cases = [("seed 1 put once", {256: prun / "p256__seed1_once", 512: v03 / "n8_n64_same_form_series_tau5000_20261214" / "n8_form_of_n64_eps_1over10000",
                                  1024: prun / "p1024__seed1_once"})]
    for sign in ("plus", "alternating"):
        for e in EPS:
            cases.append((f"{sign} every step eps={e}", {256: prun / f"p256__{sign}__eps_{e}", 512: chk / f"{sign}__tau0_table__eps_{e}",
                                                          1024: prun / f"p1024__{sign}__eps_{e}"}))
    rows = []
    summary = []
    for name, dirs in cases:
        for pa, pb in ((256, 512), (512, 1024)):
            sa = {int(p.stem.split("_")[-1]) for p in (dirs[pa] / "states").glob("state_tau_*.tri2")}
            sb = {int(p.stem.split("_")[-1]) for p in (dirs[pb] / "states").glob("state_tau_*.tri2")}
            series = []
            for s in sorted(sa & sb):
                if s > 1000:
                    break
                wp = pb + 192
                xa = load_mp(state_path(dirs[pa], s), pb + 64)
                xb = load_mp(state_path(dirs[pb], s), pb + 64)
                with mpmath.workprec(wp):
                    na = mpmath.sqrt(sum(v * v for v in xa.values()))
                    nb = mpmath.sqrt(sum(v * v for v in xb.values()))
                    tot = mpmath.mpf(0)
                    for key in set(xa) | set(xb):
                        dlt = xa.get(key, mpmath.mpf(0)) / na - xb.get(key, mpmath.mpf(0)) / nb
                        tot += dlt * dlt
                    half = float(mpmath.log(tot, 2)) / 2.0 if tot > 0 else float("-inf")
                series.append((s, half))
                rows.append([name, pa, pb, s, f"{half:.3f}"])
            win = [(s, h) for s, h in series if h > -(pa - 16) and h < -40]
            if len(win) >= 2:
                (s0, h0), (s1, h1) = win[0], win[-1]
                summary.append([name, pa, pb, s0, f"{h0:.2f}", s1, f"{h1:.2f}", f"{(h1 - h0) / (s1 - s0):.4f}"])
            else:
                summary.append([name, pa, pb, "", "", "", "", ""])
            print(*summary[-1], sep="\t", flush=True)
    write(str(OUT) + "_B", ["run", "precision_a", "precision_b", "step", "half_log2_of_sum_of_squared_differences"], rows)
    write(str(OUT) + "_B_slopes", ["run", "precision_a", "precision_b", "first_step_in_window", "value", "last_step_in_window",
                                   "value", "bits_per_step"], summary)


def write(base, head, rows):
    for ext, sep in ((".tsv", "\t"), (".txt", "  |  ")):
        with open(base + ext, "w", encoding="utf-8") as f:
            f.write(sep.join(head) + "\n")
            for r in rows:
                f.write(sep.join(str(x) for x in r) + "\n")


if __name__ == "__main__":
    readout_a()
    readout_b()
