#!/usr/bin/env python3
"""
Check of a point raised by an AI review (Reviewer3, comment 2) of the numerical
experiment paper (2026-12-28): Table 1 of the paper against Figure 2.

Reads the saved table behind Figure 2 (figure A1): for each of the 30 runs
(initial value x normalization x placement) and each step tau, log2 of the
difference between the rebuilt engine v1_0 and the old engine v0_8 as a ratio
to the largest cell.  No run is made.  Nothing is recomputed from states.

For each run it writes:
  - the first step at which the value is above -256, and above -3
  - the largest value over all steps and the step where it is taken
  - the last step at which the value is above each threshold
  - the value at step 1000
Then, per (initial value, normalization), the range over the 3 placements,
which is what Table 1 of the paper prints.

Input : ../figures_added_..._v1_20261228/data/a1_difference_new_minus_old.tsv
Output: results/first_step_over_each_threshold_by_run.tsv
        results/first_step_over_each_threshold_by_row_of_table_1.tsv
        results/summary.txt
"""
import csv, glob, math, os, sys, hashlib

here = os.path.dirname(os.path.abspath(__file__))
cands = glob.glob(os.path.join(here, "..", "figures_added_for_the_numerical_experiment_paper_from_saved_data_*_v1_20261228", "data", "a1_difference_new_minus_old.tsv"))
assert len(cands) == 1, cands
src = cands[0]
sha = hashlib.sha256(open(src, "rb").read()).hexdigest()

runs = {}
with open(src) as f:
    for r in csv.DictReader(f, delimiter="\t"):
        key = (r["initial_value"], r["normalize"], r["variant"])
        s = r["log2_difference_as_saved"]
        v = -math.inf if s == "-inf" else float(s)
        runs.setdefault(key, []).append((int(r["tau"]), v))

THR = (-256.0, -3.0)
out = []
for key in sorted(runs):
    seq = sorted(runs[key])
    assert [t for t, _ in seq] == list(range(len(seq))), key
    row = {"initial_value": key[0], "normalize": key[1], "variant": key[2], "steps": len(seq) - 1}
    for th in THR:
        over = [t for t, v in seq if v > th]
        tag = str(int(-th))
        row["first_step_over_2^-" + tag] = over[0] if over else "never"
        row["last_step_over_2^-" + tag] = over[-1] if over else "never"
        row["number_of_steps_over_2^-" + tag] = len(over)
    vmax = max(v for _, v in seq)
    row["largest_log2"] = "%.4f" % vmax
    row["step_of_largest"] = [t for t, v in seq if v == vmax][0]
    row["log2_at_last_step"] = "%.4f" % seq[-1][1]
    out.append(row)

res = os.path.join(here, "results")
cols = list(out[0].keys())
with open(os.path.join(res, "first_step_over_each_threshold_by_run.tsv"), "w") as f:
    f.write("\t".join(cols) + "\n")
    for row in out:
        f.write("\t".join(str(row[c]) for c in cols) + "\n")

groups = {}
for row in out:
    groups.setdefault((row["initial_value"], row["normalize"]), []).append(row)
lines = []
with open(os.path.join(res, "first_step_over_each_threshold_by_row_of_table_1.tsv"), "w") as f:
    f.write("initial_value\tnormalize\tplacements\tfirst_step_over_2^-256\tfirst_step_over_2^-3\tlargest_log2_by_placement\n")
    for g in sorted(groups):
        rs = groups[g]
        a = ", ".join("%s:%s" % (r["variant"], r["first_step_over_2^-256"]) for r in rs)
        b = ", ".join("%s:%s" % (r["variant"], r["first_step_over_2^-3"]) for r in rs)
        c = ", ".join("%s:%s" % (r["variant"], r["largest_log2"]) for r in rs)
        f.write("%s\t%s\t%d\t%s\t%s\t%s\n" % (g[0], g[1], len(rs), a, b, c))
        lines.append("%-6s %-10s | over 2^-256: %-40s | over 2^-3: %-40s | largest: %s" % (g[0], g[1], a, b, c))

n256 = sum(1 for r in out if r["first_step_over_2^-256"] != "never")
n3 = sum(1 for r in out if r["first_step_over_2^-3"] != "never")
with open(os.path.join(res, "summary.txt"), "w") as f:
    f.write("input sha256 %s\n" % sha)
    f.write("runs %d\n" % len(out))
    f.write("runs that go over 2^-256 at some step: %d ; never: %d\n" % (n256, len(out) - n256))
    f.write("runs that go over 2^-3 at some step: %d ; never: %d\n" % (n3, len(out) - n3))
    f.write("\n".join(lines) + "\n")
print(open(os.path.join(res, "summary.txt")).read())
