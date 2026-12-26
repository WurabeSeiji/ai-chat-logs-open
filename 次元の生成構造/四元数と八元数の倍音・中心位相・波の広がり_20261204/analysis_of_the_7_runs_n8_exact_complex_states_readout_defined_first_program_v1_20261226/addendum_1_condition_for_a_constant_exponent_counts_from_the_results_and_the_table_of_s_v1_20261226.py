#!/usr/bin/env python3
"""Addendum 1 to the analysis of the 7 runs (2026-12-26): numbers for the section
'condition on the initial value for a constant exponent' of the analysis record.

It only reads two files and counts.  No Tri, no state is advanced, nothing is rescaled.
  results/shapes_per_step.tsv   (made by analyze_the_7_runs_readouts_R1_to_R11_v1_20261226.py)
  table_of_s_for_all_c_b.tsv    (table of S for the 1,024 pairs (c, b) of the plates C^(c p^2 + b p))

Definitions:
  n(t)  exponent of sqrt 2 of the first non-zero cell at step t, with E (column R2 of shapes_per_step.tsv)
  c     n(t+1) - 3 n(t); read for every step, and reported with the number of steps for each value met
  the size at which n does not change is n = -c/2; it can be written with exact cells i^a (1+i)^n only if c is even
  for the table of S: c of a row of the kept form is its column n (S = i^a (1+i)^n C^s, so |S| = sqrt2^n)

Output: results_addendum_1/constant_exponent_counts.txt      Usage: python3 -B <this file> run
The program refuses to run if the output file exists.
"""
import collections, hashlib, os, sys, time

HERE = os.path.dirname(os.path.abspath(__file__))
F = os.path.dirname(HERE)
PER_STEP = os.path.join(HERE, "results", "shapes_per_step.tsv")
TABLE_S = os.path.join(F, "chirp_phase_plates_n8_twisted_shift_c8_equals_i_table_of_s_for_all_c_b_mod_32_and_initial_values_20261226",
                       "results", "table_of_s_for_all_c_b.tsv")
OUT_DIR = os.path.join(HERE, "results_addendum_1")
OUT = os.path.join(OUT_DIR, "constant_exponent_counts.txt")


def sha(p):
    return hashlib.sha256(open(p, "rb").read()).hexdigest()


def main():
    if os.path.exists(OUT):
        raise SystemExit("output exists; not run again")
    os.makedirs(OUT_DIR, exist_ok=True)
    L = [f"made {time.strftime('%Y-%m-%d %H:%M:%S')} by {os.path.basename(__file__)} sha256 {sha(__file__)}",
         f"input {os.path.relpath(PER_STEP, HERE)} sha256 {sha(PER_STEP)}",
         f"input {os.path.relpath(TABLE_S, F)} sha256 {sha(TABLE_S)}", "",
         "== the 7 runs: c = n(t+1) - 3 n(t) ==",
         "run; values of c met at steps 0..999 (value: steps); n at step 0; size with a constant exponent n = -c/2; with exact cells"]
    n = collections.OrderedDict()
    with open(PER_STEP) as f:
        head = f.readline().rstrip("\n").split("\t")
        col = head.index("R2_exponent_of_sqrt2_of_the_first_cell_with_E")
        for line in f:
            t = line.rstrip("\n").split("\t")
            n.setdefault(t[0], []).append(int(t[col]))
    for run, x in n.items():
        cs = collections.Counter(x[t + 1] - 3 * x[t] for t in range(len(x) - 1))
        if len(cs) == 1:
            c = next(iter(cs))
            fixed = f"{-c // 2}" if c % 2 == 0 else f"{-c}/2 (not an integer)"
            L.append(f"   {run}; {dict(cs)}; {x[0]}; {fixed}; {'can be written' if c % 2 == 0 else 'cannot be written'}"
                     + ("; the run is already at this size" if c % 2 == 0 and x[0] == -c // 2 else ""))
        else:
            L.append(f"   {run}; {dict(cs)}; {x[0]}; c is not one value; not read")
    with open(TABLE_S) as f:
        head = f.readline().rstrip("\n").split("\t")
        rows = [dict(zip(head, line.rstrip("\n").split("\t"))) for line in f]
    kept = [r for r in rows if r["kind_of_S"] == "kept_form"]
    L += ["", "== table of S: rows of the kept form by c = n of S ==", f"rows of the kept form: {len(kept)}",
          "c; rows; distinct lists of phases m; rows with all 8 phases distinct; rows with a shift in S (s != 0)"]
    for c in sorted(set(int(r["n"]) for r in kept)):
        sel = [r for r in kept if int(r["n"]) == c]
        L.append(f"   {c}; {len(sel)}; {len(set(r['m'] for r in sel))}; {sum(r['distinct_phases'] == '8' for r in sel)}; {sum(r['s'] != '0' for r in sel)}")
    for name, test in (("c even (a size with a constant exponent can be written with exact cells)", lambda c: c % 2 == 0),
                       ("c odd (it cannot)", lambda c: c % 2 == 1)):
        sel = [r for r in kept if test(int(r["n"]))]
        L.append(f"{name}: {len(sel)} rows; {len(set(r['m'] for r in sel))} lists of phases; {sum(r['distinct_phases'] == '8' for r in sel)} rows with all 8 phases distinct")
    L.append(f"rows with all 8 phases distinct: values of c met (value: rows): {dict(collections.Counter(int(r['n']) for r in kept if r['distinct_phases'] == '8'))}")
    open(OUT, "w").write("\n".join(L) + "\n")
    print("\n".join(L))


if __name__ == "__main__":
    if len(sys.argv) == 2 and sys.argv[1] == "run":
        main()
    else:
        raise SystemExit("usage: run")
