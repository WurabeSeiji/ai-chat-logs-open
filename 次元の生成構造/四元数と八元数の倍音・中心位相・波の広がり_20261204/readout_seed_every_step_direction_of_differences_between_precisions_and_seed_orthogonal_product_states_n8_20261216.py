#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Two more readouts on saved states, no new runs (2026-12-16).  N = 8.

Readout C: in which direction does the difference between the runs of different precision lie?
  For the same run at two precisions (256/512 and 512/1024), at every saved step s <= 1000:
    d = x_a/|x_a| - x_b/|x_b|   (multi-precision, |x| = sqrt(sum of squares)),
    half_log2 = log2 |d|,
    share_outside = share of |d|^2 outside W x W x W, where W = span(e_0, u), u = (e_1+...+e_7)/sqrt(7)
                    (d/|d| is converted to double precision before the projection),
    share_outside_state = the same share for the state x_b itself.
  If the difference that grows 3 times per step lies inside W x W x W, share_outside stays small while half_log2 grows.

Readout D: the seed and a product state whose vectors p (index i) and r (index k) are orthogonal to the seed direction.
  Hand derivation to be checked: for A = p x q x r with p.1 = r.1 = 0 and S = e * (all cells 1),
      Tri(A + S) = Tri(A) + 512 e^3 * (all cells 1)          (all the mixed terms vanish; N = 8).
  For the saved state x at s = 40000 of every run with the seed at every step (x scaled so that the largest cell is 1,
  e = sigma*eps/largest):
    cos_p_seed, cos_r_seed = cosines between the first singular vectors (unfoldings i and k) and (1,...,1)/sqrt(8),
    mixed = Tri(x + S) - Tri(x) - 512 e^3 * ones,
    mixed_relative = |mixed| / |Tri(x)|,   cube_relative = |512 e^3 * ones| / |Tri(x)|,
    seed_relative = |S| / |x|.
No random numbers.  No fitting.  Output: results/<this name>_C.tsv/.txt and _D.tsv/.txt
"""
import importlib.util
import math
import pathlib

import mpmath
import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location(
    "prev", HERE / "readout_seed_every_step_vectors_after_the_seed_and_growth_of_differences_between_precisions_n8_20261216.py")
pv = importlib.util.module_from_spec(spec)
spec.loader.exec_module(pv)
ro = pv.ro
OUT = HERE / "results" / pathlib.Path(__file__).stem
E0 = np.zeros(8)
E0[0] = 1.0
U = np.ones(8) / math.sqrt(7.0)
U[0] = 0.0
PW = np.outer(E0, E0) + np.outer(U, U)


def share_outside(t):
    inside = np.einsum("ia,jb,kc,abc->ijk", PW, PW, PW, t, optimize=True)
    tot = float(np.sum(t ** 2))
    return float(np.sum((t - inside) ** 2)) / tot if tot > 0 else float("nan")


def dense(vals, scale):
    t = np.zeros((8, 8, 8))
    for (i, j, k), v in vals.items():
        t[i, j, k] = float(v / scale)
    return t


def readout_c():
    v03, prun, chk = ro.V03, ro.PRUN, ro.CHK
    cases = [("seed 1 put once", {256: prun / "p256__seed1_once",
                                  512: v03 / "n8_n64_same_form_series_tau5000_20261214" / "n8_form_of_n64_eps_1over10000",
                                  1024: prun / "p1024__seed1_once"})]
    for sign in ("plus", "alternating"):
        for e in pv.EPS:
            cases.append((f"{sign} every step eps={e}", {256: prun / f"p256__{sign}__eps_{e}", 512: chk / f"{sign}__tau0_table__eps_{e}",
                                                          1024: prun / f"p1024__{sign}__eps_{e}"}))
    rows = []
    for name, dirs in cases:
        for pa, pb in ((256, 512), (512, 1024)):
            sa = {int(p.stem.split("_")[-1]) for p in (dirs[pa] / "states").glob("state_tau_*.tri2")}
            sb = {int(p.stem.split("_")[-1]) for p in (dirs[pb] / "states").glob("state_tau_*.tri2")}
            for s in sorted(sa & sb):
                if s > 1000:
                    break
                xa = pv.load_mp(pv.state_path(dirs[pa], s), pb + 64)
                xb = pv.load_mp(pv.state_path(dirs[pb], s), pb + 64)
                with mpmath.workprec(pb + 192):
                    na = mpmath.sqrt(sum(v * v for v in xa.values()))
                    nb = mpmath.sqrt(sum(v * v for v in xb.values()))
                    dlt = {key: xa.get(key, mpmath.mpf(0)) / na - xb.get(key, mpmath.mpf(0)) / nb for key in set(xa) | set(xb)}
                    nd = mpmath.sqrt(sum(v * v for v in dlt.values()))
                    if nd == 0:
                        rows.append([name, pa, pb, s, "-inf", "", f"{share_outside(dense(xb, nb)):.3e}"])
                        continue
                    half = float(mpmath.log(nd, 2))
                    d = dense(dlt, nd)
                    st = dense(xb, nb)
                rows.append([name, pa, pb, s, f"{half:.3f}", f"{share_outside(d):.3e}", f"{share_outside(st):.3e}"])
            print(name, pa, pb, "done", flush=True)
    pv.write(str(OUT) + "_C", ["run", "precision_a", "precision_b", "step", "half_log2_of_difference",
                               "share_of_difference_outside_WxWxW", "share_of_state_outside_WxWxW"], rows)


def readout_d():
    ones = np.ones((8, 8, 8))
    seed_dir = np.ones(8) / math.sqrt(8.0)
    rows = []
    for label, n, prec, d, steps in ro.RUNS:
        if n != 8 or "every step" not in label:
            continue
        last = max(int(p.stem.split("_")[-1]) for p in (d / "states").glob("state_tau_*.tri2"))
        vals = pv.load_mp(pv.state_path(d, last), prec)
        num, den = pv.EPS[label.split("eps=")[1]]
        sigma = -1 if " minus " in label else 1
        with mpmath.workprec(prec + 128):
            big = max(abs(v) for v in vals.values())
            e = float(sigma * mpmath.mpf(num) / den / big)
            x = dense(vals, big)
        vec = []
        s2 = None
        for perm in ((0, 1, 2), (2, 0, 1)):
            u, sv, _ = np.linalg.svd(np.transpose(x, perm).reshape(8, 64), full_matrices=False)
            vec.append(u[:, 0])
            if s2 is None:
                s2 = float(sv[1] ** 2 / np.sum(sv ** 2))
        tx = pv.tri(x)
        mixed = pv.tri(x + e * ones) - tx - 512.0 * e ** 3 * ones
        ntx = math.sqrt(float(np.sum(tx ** 2)))
        rows.append([label, prec, last, f"{s2:.3e}", f"{abs(float(vec[0] @ seed_dir)):.3e}", f"{abs(float(vec[1] @ seed_dir)):.3e}",
                     f"{abs(float(vec[0] @ vec[1])):.9f}", f"{abs(e) * math.sqrt(512.0) / math.sqrt(float(np.sum(x ** 2))):.3e}",
                     f"{math.sqrt(float(np.sum(mixed ** 2))) / ntx:.3e}", f"{512.0 * abs(e) ** 3 * math.sqrt(512.0) / ntx:.3e}"])
        print(*rows[-1], sep="\t", flush=True)
    pv.write(str(OUT) + "_D", ["run", "precision_bits", "saved_step_tau", "share_s2", "cos_p_seed", "cos_r_seed", "cos_p_r",
                               "seed_relative", "mixed_relative", "cube_relative"], rows)


if __name__ == "__main__":
    readout_d()
    readout_c()
