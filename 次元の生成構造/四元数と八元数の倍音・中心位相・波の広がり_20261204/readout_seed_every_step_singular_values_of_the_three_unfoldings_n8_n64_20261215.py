#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Singular values of the three unfoldings of the saved states (N = 8 and N = 64), 2026-12-15.

Question: when the seed is added to every cell at every step and c goes to 0 with all cells large,
is the state a product of three vectors (one direction), or does it keep more than one component?

For a saved state T (N x N x N) the three unfoldings are the matrices
  mode i :  rows i,  columns (j, k)
  mode j :  rows j,  columns (i, k)
  mode k :  rows k,  columns (i, j)
For each unfolding the singular values s_1 >= s_2 >= ... are computed and the shares
  s_n^2 / sum of all s^2     (n = 1, 2, 3)
are written, with the number of singular values above 1e-6 of s_1 and above 1e-12 of s_1.
A state that is a product a_i b_j c_k has share 1 in s_1 for all three unfoldings.
The octonion table has eight equal singular values (share 1/8 each) in all three unfoldings.

The cells are read with all saved digits (mpmath), divided by the largest cell of the state and
converted to float64; the singular values are computed by numpy in float64.  The division by the
largest cell only sets the unit of the readout; the runs themselves are not normalized.
Shares below about 1e-30 are therefore not resolved by this readout.
No random numbers.

Second readout (file ..._real_unit_and_sum_of_imaginary_units.tsv / .txt):
  W is the 2-dimensional space spanned by e_0 (the index of the real unit) and u = (e_1 + ... + e_7) / sqrt(7)
  (the seven indices of the imaginary units taken with equal weights).  For N = 64 the index is i = 8A + a and
  W (x) W (4-dimensional) is used for each index.  Written for each state:
    share_inside_W        (sum of squares of the projection of T on W (x) W (x) W) / (sum of squares of T)
    ratio_i, ratio_j, ratio_k   for the first singular vector of each unfolding of an N = 8 state:
                          (mean of its components 1..7) / (component 0), and the spread (max - min) of components 1..7

Third readout (file ..._n64_first_vector_in_the_4_dimensional_space.tsv / .txt), N = 64 only:
  The first singular vector v of each unfolding (64 components, index 8A + a) is expanded in the 4 orthonormal
  vectors of W (x) W:  e0 (x) e0, e0 (x) u, u (x) e0, u (x) u  (first factor = outer index A, second = inner a).
  Written: the 4 coefficients (sign fixed so that the coefficient of largest size is positive), the sum of squares
  of v outside these 4 vectors, and the share of the 2nd singular value of the 2 x 2 array of the coefficients
  (0 = v is a product of an outer vector and an inner vector).

Fourth readout (file ..._n8_first_vectors.tsv / .txt), N = 8 only (added 2026-12-16):
  The 8 components of the first singular vector of each unfolding, divided by its component of largest size.
  Written to see which indices carry the state when it is not in W (x) W (x) W.

Fifth readout (file ..._n8_runs_from_the_8_cell_states_3x3x3_space.tsv / .txt), N = 8 only (added 2026-12-16):
  For the runs that start from the 8-cell states.  The 8-cell state of seed 1 has its large cells at
  i in {6,7}, j in {0,1}, k in {6,7}; that of seed 2 at i in {2,3}, j in {0,1}, k in {2,3}.
  For each index take the 3-dimensional space spanned by the two indices of that pair and the equal-weight sum of
  the other six indices.  The readout gives the share of the sum of squares outside the product of the three
  spaces (3 x 3 x 3 = 27 dimensions), and the largest difference among the six other components of the first vectors.

Output: results/readout_seed_every_step_singular_values_of_the_three_unfoldings_n8_n64_20261215.tsv / .txt
Usage:  python3 readout_seed_every_step_singular_values_of_the_three_unfoldings_n8_n64_20261215.py
"""
import pathlib
import sys

import mpmath
import math

import numpy as np

sys.set_int_max_str_digits(0)
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE / "unified_engine_v2" / "bigexp_v0_1"))
import tri_bigexp_io as tbio  # noqa: E402

V03 = HERE / "unified_engine_v2" / "bigexp_v0_3_sparse_fullsave" / "runs"
V04 = HERE / "unified_engine_v2" / "bigexp_v0_4_sparse_seed_every_step" / "runs"
CHK = V04 / "check_n8_v0_4_vs_v0_3_stepwise_runs_20261215"
PRUN = V04 / "n8_seed_every_step_precision_256_and_1024_to_40000_20261215"
N64 = V04 / "n64_seed_on_every_cell_at_every_step_plus_and_alternating_20261215"
OUT = HERE / "results" / "readout_seed_every_step_singular_values_of_the_three_unfoldings_n8_n64_20261215"

EPS = ["1over10000", "1over640000", "1over40960000"]
RUNS = []   # (label, N, precision, folder, steps)
N8_STEPS = [0, 20, 60, 100, 1000, 5000, 10000, 20000, 30000, 40000]
RUNS.append(("N=8 no seed", 8, 512, V04 / "n8_no_seed_controls_same_conditions_as_seed_every_step_to_40000_20261215" / "tau0_table__no_seed", [0, 40000]))
RUNS.append(("N=8 seed 1 put once", 8, 512, V03 / "n8_n64_same_form_series_tau5000_20261214" / "n8_form_of_n64_eps_1over10000", [0, 20, 100, 300, 400, 5000]))
for sign in ("plus", "alternating"):
    for e in EPS:
        RUNS.append((f"N=8 {sign} every step eps={e}", 8, 512, CHK / f"{sign}__tau0_table__eps_{e}", N8_STEPS))
for prec in (256, 1024):
    for sign in ("plus", "alternating"):
        for e in EPS:
            RUNS.append((f"N=8 {sign} every step eps={e}", 8, prec, PRUN / f"p{prec}__{sign}__eps_{e}", [40000]))
# 2026-12-16: the runs with -eps (engine v0_3, one step at a time) and the runs that start from the 8-cell states,
# so that the statement "every run with the seed at every step enters the 2 x 2 x 2 space" is read on all of them.
V03M = V03 / "n8_seed_on_every_cell_at_every_step_minus_and_alternating_20261215"
for e in EPS:
    RUNS.append((f"N=8 minus every step eps={e}", 8, 512, V03M / f"tau0_table__all512_every_step__minus__eps_{e}", [5000, 40000]))
for bg in ("tau5000_bg_seed1", "tau5000_bg_seed2"):
    for e in EPS:
        RUNS.append((f"N=8 from {bg} plus every step eps={e}", 8, 512, CHK / f"plus__{bg}__eps_{e}", [0, 5000, 40000]))
        RUNS.append((f"N=8 from {bg} alternating every step eps={e}", 8, 512, CHK / f"alternating__{bg}__eps_{e}", [5000, 40000]))
        RUNS.append((f"N=8 from {bg} minus every step eps={e}", 8, 512, V03M / f"{bg}__all512_every_step__minus__eps_{e}", [5000, 40000]))
RUNS.append(("N=64 no seed", 64, 512, V03 / "n8_n64_no_seed_tau5000_20261214" / "n64_no_seed", [0, 400]))
RUNS.append(("N=64 seed 2 put once", 64, 512, V03 / "n8_n64_same_form_series_tau5000_20261214" / "n64_form_of_n512_eps_1over640000", [0, 100, 300, 400]))
if N64.exists():
    for d in sorted(p for p in N64.iterdir() if p.is_dir() and (p / "run_done.json").exists()):
        sign = "plus" if "__plus__" in d.name else "alternating"
        RUNS.append((f"N=64 {sign} every step eps=1over10000", 64, 512, d, [0, 10, 20, 30, 60, 100, 200, 300, 400]))


def dense(path, n, prec):
    ents = tbio.load_bigexp_state_mpmath(str(path), prec_bits=prec + 128)["entries"]
    t = np.zeros((n, n, n))
    with mpmath.workprec(prec + 128):
        emax = max(e for (_, e) in ents.values())
        vals = {k: mpmath.ldexp(m, e - emax) for k, (m, e) in ents.items()}
        big = max(abs(v) for v in vals.values())
        for (i, j, k), v in vals.items():
            t[i, j, k] = float(v / big)
    return t


def unfold_sv(t, n):
    out = []
    for name, perm in (("i", (0, 1, 2)), ("j", (1, 0, 2)), ("k", (2, 0, 1))):
        s = np.linalg.svd(np.transpose(t, perm).reshape(n, n * n), compute_uv=False)
        sh = s ** 2 / np.sum(s ** 2)
        out.append((name, sh[0], sh[1], sh[2], int(np.sum(s > 1e-6 * s[0])), int(np.sum(s > 1e-12 * s[0]))))
    return out


def w_basis(n):
    e0 = np.zeros(8); e0[0] = 1.0
    u = np.ones(8); u[0] = 0.0; u /= np.sqrt(7.0)
    w = np.stack([e0, u])                      # 2 x 8
    return w if n == 8 else np.kron(w, w)       # 4 x 64 (index = 8A + a)


def second_readout(t, n):
    w = w_basis(n)
    core = np.einsum("ai,bj,ck,ijk->abc", w, w, w, t)
    share = float(np.sum(core ** 2) / np.sum(t ** 2))
    out = [f"{share:.15f}", f"{1.0 - share:.3e}"]
    if n == 8:
        for perm in ((0, 1, 2), (1, 0, 2), (2, 0, 1)):
            u, sv, _ = np.linalg.svd(np.transpose(t, perm).reshape(8, 64))
            v = u[:, 0]
            if abs(v[0]) > 0:
                r = v[1:] / v[0]
                out += [f"{np.mean(r):.12f}", f"{np.max(r) - np.min(r):.2e}"]
            else:
                out += ["", ""]
    else:
        out += [""] * 6
    return out


def third_readout(t):
    w = w_basis(64)                                  # rows: e0e0, e0u, ue0, uu
    out = []
    for perm in ((0, 1, 2), (1, 0, 2), (2, 0, 1)):
        u, _, _ = np.linalg.svd(np.transpose(t, perm).reshape(64, 4096), full_matrices=False)
        v = u[:, 0]
        c = w @ v
        if c[np.argmax(np.abs(c))] < 0:
            c = -c
        sv = np.linalg.svd(c.reshape(2, 2), compute_uv=False)
        out += [f"{x:.12f}" for x in c] + [f"{abs(1.0 - float(np.sum(c ** 2))):.2e}", f"{sv[1] ** 2 / np.sum(sv ** 2):.6e}"]
    return out


def fourth_readout(t):
    out = []
    for perm in ((0, 1, 2), (1, 0, 2), (2, 0, 1)):
        u, _, _ = np.linalg.svd(np.transpose(t, perm).reshape(8, 64), full_matrices=False)
        v = u[:, 0]
        v = v / v[np.argmax(np.abs(v))]
        out.append(" ".join(f"{x:+.6f}" for x in v))
    return out


def fifth_readout(t, pair_ik, pair_j):
    def space(pair):
        rest = [x for x in range(8) if x not in pair]
        b = np.zeros((3, 8))
        b[0, pair[0]] = 1.0
        b[1, pair[1]] = 1.0
        b[2, rest] = 1.0 / math.sqrt(6.0)
        return b, rest
    bi, rest_i = space(pair_ik)
    bj, rest_j = space(pair_j)
    core = np.einsum("ai,bj,ck,ijk->abc", bi, bj, bi, t)
    total = float(np.sum(t * t))
    outside = 1.0 - float(np.sum(core * core)) / total
    spreads = []
    for perm, rest in (((0, 1, 2), rest_i), ((1, 0, 2), rest_j), ((2, 0, 1), rest_i)):
        u, _, _ = np.linalg.svd(np.transpose(t, perm).reshape(8, 64), full_matrices=False)
        v = u[:, 0] / np.max(np.abs(u[:, 0]))
        spreads.append(float(np.max(v[rest]) - np.min(v[rest])))
    return [f"{outside:.3e}"] + [f"{x:.2e}" for x in spreads]


def main():
    head = ["run", "N", "precision_bits", "step", "unfolding", "share_s1", "share_s2", "share_s3",
            "count_above_1e-6_of_s1", "count_above_1e-12_of_s1"]
    rows = []
    rows2 = []
    rows3 = []
    rows4 = []
    rows5 = []
    for label, n, prec, d, steps in RUNS:
        first = sorted((d / "states").glob("state_tau_*.tri2"))
        tau0 = int(first[0].stem.split("_")[-1])
        for st in steps:
            p = d / "states" / f"state_tau_{tau0 + st:06d}.tri2"
            if not p.exists():
                continue
            t = dense(p, n, prec)
            rows2.append([label, n, prec, st] + second_readout(t, n))
            if n == 8:
                rows4.append([label, n, prec, st] + fourth_readout(t))
            if n == 8 and "from tau5000_bg_seed" in label:
                pair_ik = (6, 7) if "seed1" in label else (2, 3)
                rows5.append([label, n, prec, st, "{%d,%d}" % pair_ik, "{0,1}"] + fifth_readout(t, pair_ik, (0, 1)))
            if n == 64:
                rows3.append([label, n, prec, st] + third_readout(t))
            for name, a, b, c, n6, n12 in unfold_sv(t, n):
                rows.append((label, n, prec, st, name, f"{a:.15f}", f"{b:.6e}", f"{c:.6e}", n6, n12))
            print(*rows[-3], sep="\t", flush=True)
            print(*rows[-2], sep="\t", flush=True)
            print(*rows[-1], sep="\t", flush=True)
    head2 = ["run", "N", "precision_bits", "step", "share_inside_W", "share_outside_W",
             "ratio_i", "spread_i", "ratio_j", "spread_j", "ratio_k", "spread_k"]
    for ext, sep in ((".tsv", "\t"), (".txt", "  |  ")):
        with open(str(OUT) + "_real_unit_and_sum_of_imaginary_units" + ext, "w", encoding="utf-8") as f:
            f.write(sep.join(head2) + "\n")
            for r in rows2:
                f.write(sep.join(str(x) for x in r) + "\n")
    for ext, sep in ((".tsv", "\t"), (".txt", "  |  ")):
        with open(str(OUT) + "_n8_first_vectors" + ext, "w", encoding="utf-8") as f:
            f.write(sep.join(["run", "N", "precision_bits", "step", "vector_i_components_0_to_7",
                              "vector_j_components_0_to_7", "vector_k_components_0_to_7"]) + "\n")
            for r in rows4:
                f.write(sep.join(str(x) for x in r) + "\n")
    for ext, sep in ((".tsv", "\t"), (".txt", "  |  ")):
        with open(str(OUT) + "_n8_runs_from_the_8_cell_states_3x3x3_space" + ext, "w", encoding="utf-8") as f:
            f.write(sep.join(["run", "N", "precision_bits", "step", "pair_of_i_and_k", "pair_of_j",
                              "share_outside_the_3x3x3_space", "spread_of_the_other_six_components_vector_i",
                              "spread_vector_j", "spread_vector_k"]) + "\n")
            for r in rows5:
                f.write(sep.join(str(x) for x in r) + "\n")
    head3 = ["run", "N", "precision_bits", "step"]
    for x in "ijk":
        head3 += [f"{x}_e0e0", f"{x}_e0u", f"{x}_ue0", f"{x}_uu", f"{x}_outside", f"{x}_share_s2_of_2x2"]
    for ext, sep in ((".tsv", "\t"), (".txt", "  |  ")):
        with open(str(OUT) + "_n64_first_vector_in_the_4_dimensional_space" + ext, "w", encoding="utf-8") as f:
            f.write(sep.join(head3) + "\n")
            for r in rows3:
                f.write(sep.join(str(x) for x in r) + "\n")
    for ext, sep in ((".tsv", "\t"), (".txt", "  |  ")):
        with open(str(OUT) + ext, "w", encoding="utf-8") as f:
            f.write(sep.join(head) + "\n")
            for r in rows:
                f.write(sep.join(str(x) for x in r) + "\n")
    plot(rows, rows2)


def plot(rows, rows2):
    """Figure: second singular value share (unfolding i) and share outside W, against the step, 512-bit runs."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    pal = ["#4C78A8", "#E45756", "#F58518", "#54A24B", "#B279A2", "#72B7B2", "#9D755D", "#333333"]
    plt.rcParams.update({"font.family": "Hiragino Sans", "axes.unicode_minus": False, "font.size": 10,
                         "savefig.dpi": 200, "axes.grid": True, "grid.alpha": 0.25, "grid.linestyle": "--"})
    fig, axes = plt.subplots(1, 2, figsize=(15.0, 9.6))
    labels = []
    for r in rows2:
        if r[2] == 512 and r[0] not in labels:
            labels.append(r[0])
    for n, lab in enumerate(labels):
        ls = "--" if ("no seed" in lab or "once" in lab) else "-"
        col = pal[n % 8]
        mk = "s" if lab.startswith("N=64") else "o"
        a = [(max(r[3], 1), float(r[6])) for r in rows if r[0] == lab and r[2] == 512 and r[4] == "i"]
        b = [(max(r[3], 1), max(abs(float(r[5])), 1e-16)) for r in rows2 if r[0] == lab and r[2] == 512]
        axes[0].plot([x for x, _ in a], [max(y, 1e-32) for _, y in a], lw=1.3, color=col, linestyle=ls, marker=mk, ms=3.5, label=lab)
        axes[1].plot([x for x, _ in b], [y for _, y in b], lw=1.3, color=col, linestyle=ls, marker=mk, ms=3.5, label=lab)
    for ax in axes:
        ax.set_xscale("log"); ax.set_yscale("log"); ax.set_xlabel("step (step 0 drawn at 1)")
    axes[0].set_ylabel("share of the second singular value, s_2^2 / sum s^2")
    axes[0].set_title("unfolding by the index i: share of the second singular value\n(a product of three vectors has 0; float64 floor about 1e-30)", fontsize=9.5)
    axes[1].set_ylabel("share of the sum of squares outside W x W x W")
    axes[1].set_title("share outside the space spanned by the real unit and\nthe equal sum of the seven imaginary units (float64 floor 1e-16)", fontsize=9.5)
    # the legend is put below the two panels so that it does not cover the curves (changed 2026-12-16)
    handles, names = axes[1].get_legend_handles_labels()
    fig.legend(handles, names, loc="lower center", ncol=3, fontsize=7, frameon=False)
    fig.suptitle("Fig. 4-5: the states with the seed at every step lie in a 2 x 2 x 2 space (real unit, equal sum of the imaginary units); 512 bit",
                 fontsize=12, fontweight="bold")
    fig.tight_layout(rect=(0, 0.36, 1, 0.95))
    fig.savefig(str(OUT) + ".png")


if __name__ == "__main__":
    main()
