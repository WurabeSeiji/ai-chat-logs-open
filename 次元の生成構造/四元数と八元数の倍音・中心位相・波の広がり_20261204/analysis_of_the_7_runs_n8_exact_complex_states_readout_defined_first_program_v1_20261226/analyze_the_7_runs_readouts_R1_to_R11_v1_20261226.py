#!/usr/bin/env python3
"""Detailed analysis of the saved states of the 7 runs of 2026-12-26 at N = 8, version 1.

This program implements the readouts R1 to R11 and the checks a to e of the document
  読出しの定義_N8の走行7本の詳細分析_プログラムを書く前に固定_20261226.md
and nothing else.  It only READS saved state files, initial-value files and two tables.
It does not compute Tri, does not advance any state and does not start the engine.
All quantities are exact (cells are i^a (1+i)^n; integers and Gaussian rationals), except check b,
which compares the exact conversion with floating point on purpose.

If a definition has to change: add to the document, copy this file to a new version (v2, ...) and
write to a new results folder.  This file is not edited after its run.

Usage:  python3 -B analyze_the_7_runs_readouts_R1_to_R11_v1_20261226.py run
        (start it with start_detached_v1_20261226.py; it runs the checks first and stops if one fails)
"""
import cmath, collections, hashlib, itertools, os, sys, time
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
F = os.path.dirname(HERE)
D5 = "complex_initial_value_sets_n8_exact_cells_5_sets_initial_values_only_20261226"
D2 = "chirp_phase_plates_n8_twisted_shift_c8_equals_i_table_of_s_for_all_c_b_mod_32_and_initial_values_20261226"
RUN5 = "run_n8_complex_initial_value_sets_5_sets_bitexact_v1_1_no_normalization_1000_steps_all_states_saved_20261226"
RUN2 = "run_n8_chirp_phase_plates_2_files_bitexact_v1_1_no_normalization_1000_steps_all_states_saved_20261226"
TABLE_S = os.path.join(F, D2, "results", "table_of_s_for_all_c_b.tsv")
ENUM = os.path.join(F, "exact_cells_8_phases_times_power_of_2_enumeration_of_2x2x2_states_closed_under_tri_20261226",
                    "results", "states_kept_never_fail_not_all_zero_not_real_equivalent.tsv")
# (name of the run, folder of the run, folder of the initial value, the run is one of the two with quadratic plate phases)
RUNS = [(n, RUN5, D5, False) for n in ("set_1_real_control_array_1", "set_2_shape_period_1_phase_fixed",
                                       "set_3_shape_period_2_phase_period_8", "set_4_cells_of_different_sizes",
                                       "set_5_zero_cells_at_the_end_of_the_2x2x2_enumeration")] + \
       [(n, RUN2, D2, True) for n in ("chirp_c_1_b_3_moving_pattern", "chirp_c_1_b_15_control_pattern_does_not_move")]
N = 8
STEPS = 1000
OUT = os.path.join(HERE, "results")
M_OF_1_3 = [0, 4, 10, 18, 28, 8, 22, 6]     # plate phases of (c, b) = (1, 3), used only in check d


# ---------- reading ----------

def part(m, e):
    """One part (real or imaginary) of a cell.  None if zero, else (sign, exponent of 2).  The stored value is 0.1 (binary) x 2^e."""
    if m == "0":
        if e != "0":
            raise ValueError("zero part with an exponent")
        return None
    neg = m.startswith("-"); body = m[1:] if neg else m
    if body != "0.8@0":
        raise ValueError("mantissa with more than 1 bit: " + m)
    return (-1 if neg else 1, int(e) - 1)


def read_state(path):
    """Returns (tau, E, cells).  cells[(i, j, k)] = (a8, n): value of the cell = exp(i pi a8 / 4) * sqrt(2)^n * 2^E."""
    head = {}; cells = {}
    with open(path) as f:
        for line in f:
            t = line.split()
            if not t or t[0] == "#":
                continue
            if t[0] in ("N", "PREC_BITS", "TAU", "E_DEC", "NZ", "FORMAT"):
                head[t[0]] = t[1]; continue
            if len(t) not in (5, 7):
                raise ValueError("row with a wrong number of columns in " + path)
            pos = (int(t[0]), int(t[1]), int(t[2]))
            re = part(t[3], t[4]); im = part(t[5], t[6]) if len(t) == 7 else None
            if re and im:
                if re[1] != im[1]:
                    raise ValueError("real and imaginary parts of different sizes in " + path)
                a8 = {(1, 1): 1, (-1, 1): 3, (-1, -1): 5, (1, -1): 7}[(re[0], im[0])]; n = 2 * re[1] + 1
            elif re:
                a8 = 0 if re[0] > 0 else 4; n = 2 * re[1]
            elif im:
                a8 = 2 if im[0] > 0 else 6; n = 2 * im[1]
            else:
                raise ValueError("cell with both parts zero in " + path)
            if pos in cells:
                raise ValueError("cell written twice in " + path)
            cells[pos] = (a8, n)
    if int(head["N"]) != N or int(head["NZ"]) != len(cells):
        raise ValueError("header does not agree with the rows in " + path)
    return int(head["TAU"]), int(head["E_DEC"]), cells


# ---------- R1, R2 ----------

def shape_of(cells):
    """R1 and R2.  Every cell divided by the first non-zero cell in ascending (i, j, k): phases and exponents are subtracted."""
    keys = sorted(cells); a0, n0 = cells[keys[0]]
    return tuple((k, (cells[k][0] - a0) % 8, cells[k][1] - n0) for k in keys), keys[0], a0, n0


# ---------- exact arrays ----------

def unit(a8, k):
    """exp(i pi a8 / 4) * sqrt(2)^k for k >= 0 and a8 = k (mod 2), as a Gaussian integer (python complex with integer parts)."""
    if k < 0 or (a8 - k) % 2 != 0:
        raise ValueError("unit: not a Gaussian integer")
    z = 1
    for _ in range(k):
        z = z * (1 + 1j)
    return z * (1, 1j, -1, -1j)[((a8 - k) // 2) % 4]


def array_of(shape):
    """The shape as an 8x8x8 array of Gaussian integers.  All cells are multiplied by one common number
    (sqrt 2 to the power -kmin with a phase of -kmin eighths) so that the smallest cell has size 1."""
    kmin = min(n for _, _, n in shape)
    A = np.zeros((N, N, N), dtype=complex)
    for (i, j, k), a8, n in shape:
        A[i, j, k] = unit((a8 - kmin) % 8, n - kmin)
    return A


def same_up_to_factor(A, B):
    """True if A = c B for one number c.  Exact: the masks agree and A * b = B * a for one non-zero cell b of B and the cell a of A there."""
    if not np.array_equal(A != 0, B != 0):
        return False
    if not (B != 0).any():
        return True
    idx = tuple(np.argwhere(B != 0)[0])
    return bool(np.array_equal(A * B[idx], B * A[idx]))


def matrix_C():
    """The twisted shift: C e_k = e_(k+1), C e_7 = i e_0.  C^8 = i."""
    C = np.zeros((N, N), dtype=complex)
    for k in range(N):
        C[(k + 1) % N, k] = 1j if k == N - 1 else 1
    return C


def powers_of_C():
    pw = [np.eye(N, dtype=complex)]; C = matrix_C()
    for _ in range(31):
        pw.append(C @ pw[-1])
    return pw


def gi(z):
    return f"{int(round(z.real))}{int(round(z.imag)):+d}i"


def describe(z):
    """A Gaussian integer of the form i^a (1+i)^n as 'phase a8/8, sqrt2^n'; any other number as itself."""
    re, im = int(round(z.real)), int(round(z.imag))
    m = re * re + im * im
    if m and m & (m - 1) == 0 and (re == 0 or im == 0 or abs(re) == abs(im)):
        if re != 0 and im != 0:
            a8 = {(1, 1): 1, (-1, 1): 3, (-1, -1): 5, (1, -1): 7}[((re > 0) - (re < 0), (im > 0) - (im < 0))]
        elif im == 0:
            a8 = 0 if re > 0 else 4
        else:
            a8 = 2 if im > 0 else 6
        return f"phase {a8}/8 sqrt2^{m.bit_length() - 1}"
    return gi(z) + " (not of the form)"


# ---------- R7, R8 ----------

def relations(M):
    """R7.  R_pq = M_q M_p^(-1) over the Gaussian rationals.  Returns None if a plate has no inverse,
    else a dict (p, q) -> text of the matrix R_pq for all ordered pairs p != q, and the texts of the
    7 changes of the neighbour relation R_(p+1,p+2) R_(p,p+1)^(-1) = M_(p+2) M_(p+1)^(-1) M_p M_(p+1)^(-1)."""
    from sympy import Matrix, I, Integer, QQ_I
    from sympy.polys.matrices import DomainMatrix
    from sympy.polys.matrices.exceptions import DMNonInvertibleMatrixError
    dm = []; inv = []
    for m in M:
        x = DomainMatrix.from_Matrix(Matrix(N, N, lambda i, k: Integer(int(round(m[i, k].real))) + I * Integer(int(round(m[i, k].imag))))).convert_to(QQ_I)
        dm.append(x)
        try:
            inv.append(x.inv())
        except DMNonInvertibleMatrixError:
            inv.append(None)
    ninv = sum(x is not None for x in inv)
    if ninv < N:
        return ninv, None, None
    key = {(p, q): str((dm[q] * inv[p]).to_Matrix().tolist()) for p in range(N) for q in range(N) if p != q}
    change = [str((dm[p + 2] * inv[p + 1] * dm[p] * inv[p + 1]).to_Matrix().tolist()) for p in range(N - 2)]
    return ninv, key, change


def relation_counts(key, change):
    pairs = [(p, q) for p in range(N) for q in range(p + 1, N)]
    distinct = len(set(key[x] for x in pairs))
    merged = {}
    ids = {}
    for (p, q) in pairs:
        merged[(p, q)] = ids.setdefault(frozenset((key[(p, q)], key[(q, p)])), len(ids))
    sizes = sorted(collections.Counter(merged.values()).values(), reverse=True)
    neigh = [merged[(p, p + 1)] for p in range(N - 1)]
    return distinct, len(ids), sizes, neigh, len(set(change)) == 1


# ---------- R3 to R11 for one shape ----------

def measures(A, key0, chirp):
    """A: array of the shape.  key0: relations of the shape of step 0 of the same run (or None).  Returns an ordered dict."""
    m = collections.OrderedDict()
    nz = A != 0; sq = A.real ** 2 + A.imag ** 2
    m["cells_not_zero"] = int(nz.sum())
    for s in range(3):                                                    # R3
        other = tuple(x for x in range(3) if x != s)
        cnt = [int(v) for v in nz.sum(axis=other)]; siz = [int(round(v)) for v in sq.sum(axis=other)]
        m[f"R3_slot{s + 1}_cells_by_index"] = " ".join(map(str, cnt))
        m[f"R3_slot{s + 1}_sum_of_squares_by_index"] = " ".join(map(str, siz))
        m[f"R3_slot{s + 1}_same_for_all_indices"] = int(len(set(siz)) == 1 and len(set(cnt)) == 1)
    sym = []                                                              # R4
    for perm in itertools.permutations(range(3)):
        B = A.transpose(perm)
        sym.append("".join(str(x + 1) for x in perm) + ":" + ("same" if same_up_to_factor(B, A) else ("conjugate" if same_up_to_factor(np.conj(B), A) else "different")))
    m["R4_exchange_of_slots"] = " ".join(sym)
    M = [A[:, p, :] for p in range(N)]
    m["R5_commuting_pairs_of_28"] = sum(1 for p in range(N) for q in range(p + 1, N) if np.array_equal(M[p] @ M[q], M[q] @ M[p]))
    S = sum(x @ x for x in M); snz = S != 0                               # R6
    if not snz.any():
        m["R6_S"] = "zero"; m["R6_S_entries"] = ""
    else:
        scalar = bool(np.array_equal(S, S[0, 0] * np.eye(N)))
        mono = bool((snz.sum(axis=0) == 1).all() and (snz.sum(axis=1) == 1).all())
        kind = "multiple of the identity" if scalar else ("one entry in every row and column" if mono else "other")
        if mono and not scalar:
            hit = [s for s, P in enumerate(powers_of_C()) if same_up_to_factor(S, P)]
            kind += "; a number times C^" + (str(hit[0]) if hit else "none")
        m["R6_S"] = kind
        m["R6_S_entries"] = "; ".join(f"{k}: {v}" for k, v in sorted(collections.Counter(describe(z) for z in S[snz]).items()))
    ninv, key, change = relations(M)                                       # R7, R8
    m["R7_plates_with_inverse"] = ninv
    if key is None:
        for c in ("R7_distinct_R_of_28", "R7_distinct_R_and_inverse_as_one", "R7_pairs_in_each_class", "R7_classes_of_the_7_neighbours",
                  "R7_distinct_among_the_7_neighbours", "R7_change_of_neighbour_relation_is_one_fixed_matrix", "R8_relations_same_as_step_0"):
            m[c] = "not defined"
    else:
        distinct, merged, sizes, neigh, fixed = relation_counts(key, change)
        m["R7_distinct_R_of_28"] = distinct; m["R7_distinct_R_and_inverse_as_one"] = merged
        m["R7_pairs_in_each_class"] = " ".join(map(str, sizes)); m["R7_classes_of_the_7_neighbours"] = " ".join(map(str, neigh))
        m["R7_distinct_among_the_7_neighbours"] = len(set(neigh)); m["R7_change_of_neighbour_relation_is_one_fixed_matrix"] = int(fixed)
        m["R8_relations_same_as_step_0"] = "not defined" if key0 is None else int(all(key[x] == key0[x] for x in key))
    if chirp:                                                              # R9
        pw = powers_of_C(); d = {}
        for p in range(N):
            for q in range(p + 1, N):
                hit = [x for x in range(32) if np.array_equal(M[q], pw[x] @ M[p])]
                d[(p, q)] = hit[0] if len(hit) == 1 else None
        if any(v is None for v in d.values()):
            m["R9_d_of_neighbours"] = m["R9_d_of_28_pairs"] = m["R9_distinct_d"] = m["R9_distinct_d_and_32_minus_d_as_one"] = "not defined"
        else:
            m["R9_d_of_neighbours"] = " ".join(str(d[(p, p + 1)]) for p in range(N - 1))
            m["R9_d_of_28_pairs"] = " ".join(str(d[k]) for k in sorted(d))
            m["R9_distinct_d"] = len(set(d.values())); m["R9_distinct_d_and_32_minus_d_as_one"] = len(set(min(v, 32 - v) for v in d.values()))
    else:
        m["R9_d_of_neighbours"] = m["R9_d_of_28_pairs"] = m["R9_distinct_d"] = m["R9_distinct_d_and_32_minus_d_as_one"] = "not read (plates are not powers of C)"
    m["R10_sum_of_cells"] = gi(A.sum()); m["R10_sum_of_squares_of_cells"] = gi((A * A).sum())
    return m, key


# ---------- checks a to e ----------

def selfcheck():
    L = []; ok = True
    bad = 0                                                                # a
    for name, run, init, _ in RUNS:
        _, e0, c0 = read_state(os.path.join(F, run, "runs", name, "states", "state_tau_000000.tri2"))
        _, ei, ci = read_state(os.path.join(F, init, "init", name + ".tri2"))
        if e0 != 0 or ei != 0 or c0 != ci:
            bad += 1
    L.append(f"check a: cells of the step-0 state file = cells of the initial-value file, 7 runs; runs that differ: {bad}: {'passed' if bad == 0 else 'FAILED'}"); ok &= bad == 0
    worst = 0.0; n = 0                                                     # b
    for a8 in range(8):
        for k in range(13):
            if (a8 - k) % 2 == 0:
                worst = max(worst, abs(unit(a8, k) - cmath.exp(1j * cmath.pi * a8 / 4) * 2 ** (k / 2))); n += 1
    L.append(f"check b: unit(a8, k) against floating point, {n} cases; largest difference {worst:.3e}: {'passed' if worst < 1e-9 else 'FAILED'}"); ok &= worst < 1e-9
    pw = powers_of_C(); C = matrix_C()                                     # c
    c8 = np.array_equal(pw[8], 1j * np.eye(N)); c32 = np.array_equal(C @ pw[31], np.eye(N))
    L.append(f"check c: C^8 = i I: {c8}; C^32 = I: {c32}: {'passed' if c8 and c32 else 'FAILED'}"); ok &= c8 and c32
    M = [pw[x] for x in M_OF_1_3]                                          # d
    ninv, key, change = relations(M)
    distinct, merged, sizes, neigh, fixed = relation_counts(key, change)
    dd = [(M_OF_1_3[q] - M_OF_1_3[p]) % 32 for p in range(N) for q in range(p + 1, N)]
    want = (len(set(dd)), len(set(min(v, 32 - v) for v in dd)))
    good = ninv == N and (distinct, merged) == want and fixed
    L.append(f"check d: plates C^m with m of (1, 3): distinct R {distinct}, with inverse as one {merged}; from the differences of m {want[0]}, {want[1]}; change of the neighbour relation one fixed matrix {fixed}: {'passed' if good else 'FAILED'}"); ok &= good
    A = np.zeros((N, N, N), dtype=complex); A[0, 1, 2] = 1 + 1j; A[3, 3, 3] = 2; A[7, 0, 5] = -1j   # e
    B = A * (1 - 1j); Cc = B.copy(); Cc[3, 3, 3] = 3; Dd = B.copy(); Dd[1, 1, 1] = 1
    res = (same_up_to_factor(B, A), same_up_to_factor(Cc, A), same_up_to_factor(Dd, A), same_up_to_factor(np.zeros((2, 2)), np.zeros((2, 2))))
    good = res == (True, False, False, True)
    L.append(f"check e: 'same up to one factor' on made examples (a multiple, one cell changed, one cell added, both zero) = {res}: {'passed' if good else 'FAILED'}"); ok &= good
    return ok, L


# ---------- counts of freedom from the two tables ----------

def freedom():
    L = ["== table of S for the 1,024 pairs (c, b); plates C^(c p^2 + b p) =="]
    with open(TABLE_S) as f:
        head = f.readline().rstrip("\n").split("\t")
        rows = [dict(zip(head, line.rstrip("\n").split("\t"))) for line in f]
    kept = [r for r in rows if r["kind_of_S"] == "kept_form"]
    L.append(f"rows {len(rows)}; S zero {sum(r['kind_of_S'] == 'zero' for r in rows)}; S of the kept form {len(kept)}; distinct lists of phases m among the kept form {len(set(r['m'] for r in kept))}")
    def k3(r):
        return (int(r["distinct_phases"]), "S with a shift (s != 0)" if r["s"] != "0" else "S without a shift (s = 0)", int(r["n"]))
    L.append("kept form by (distinct phases among the 8 plates; S with or without a shift; size of S as a power of sqrt 2): rows; distinct lists of phases")
    for k in sorted(set(k3(r) for r in kept)):
        sel = [r for r in kept if k3(r) == k]
        L.append(f"   {k[0]} phases; {k[1]}; |S| = sqrt2^{k[2]}: {len(sel)} rows; {len(set(r['m'] for r in sel))} lists")
    L.append("rows with all 8 phases distinct and S of the kept form: (c, b); m; a n s of S = i^a (1+i)^n C^s; distinct pair differences of 28; neighbour differences")
    for r in kept:
        if r["distinct_phases"] == "8":
            L.append(f"   ({r['c']}, {r['b']}); m = {r['m']}; a = {r['a']} n = {r['n']} s = {r['s']}; {r['distinct_pair_differences_of_28']}; {r['neighbour_differences']}")
    L += ["", "== 2x2x2 enumeration: states kept 40 steps, not all zero, not equivalent to a real state =="]
    c = collections.Counter(); tot = 0
    with open(ENUM) as f:
        head = f.readline().rstrip("\n").split("\t")
        for line in f:
            r = dict(zip(head, line.rstrip("\n").split("\t"))); tot += 1
            tail = r["g8_tail"]
            per = next(p for p in (1, 2, 4, 8) if tail == tail[:p] * (8 // p))     # smallest period of the 8 recorded phases
            c[(r["stage"], "no zero cell at the end" if r["zeros_final"] == "0" else "zero cells at the end", int(r["period"]), per)] += 1
    L.append(f"rows {tot}")
    L.append("by (stage; zero cells; period of the shape; period of the 8 recorded phases of the reference cell): states")
    for k in sorted(c):
        L.append(f"   stage {k[0]}; {k[1]}; shape period {k[2]}; phase period {k[3]}: {c[k]}")
    return L


# ---------- main ----------

def period(x, start):
    """Smallest p (up to 64) with x[s] = x[s + p] for every s from start; None if there is none."""
    for p in range(1, 65):
        if all(x[s] == x[s + p] for s in range(start, len(x) - p)):
            return p
    return None


def main():
    os.makedirs(OUT, exist_ok=True)
    print(time.strftime("%Y-%m-%d %H:%M:%S"), "start; program", os.path.basename(__file__),
          "sha256", hashlib.sha256(open(__file__, "rb").read()).hexdigest(), flush=True)
    ok, L = selfcheck()
    open(os.path.join(OUT, "selfcheck.txt"), "w").write("\n".join(L) + "\n")
    for x in L:
        print(x, flush=True)
    if not ok:
        print("a check failed; the analysis is not made", flush=True); sys.exit(1)
    per_step = open(os.path.join(OUT, "shapes_per_step.tsv"), "w")
    per_step.write("run\ttau\tR1_shape_class\tcells_not_zero\tfirst_cell_not_zero\tR2_phase_of_the_first_cell_in_eighths\tR2_exponent_of_sqrt2_of_the_first_cell_with_E\tE_DEC\n")
    summ = []; txt = []; table = []
    for name, run, _, chirp in RUNS:
        ids = {}; reps = {}; seq = []; phases = []; exps = []
        for t in range(STEPS + 1):
            tau, E, cells = read_state(os.path.join(F, run, "runs", name, "states", f"state_tau_{t:06d}.tri2"))
            if tau != t:
                raise ValueError("TAU of the file does not agree with its name")
            sh, first, a0, n0 = shape_of(cells)
            if sh not in ids:
                ids[sh] = len(ids); reps[ids[sh]] = (t, sh)
            seq.append(ids[sh]); phases.append(a0); exps.append(n0 + 2 * E)
            per_step.write(f"{name}\t{t}\t{ids[sh]}\t{len(cells)}\t{first[0]} {first[1]} {first[2]}\t{a0}\t{n0 + 2 * E}\t{E}\n")
        rec = [exps[t + 1] - 3 * exps[t] for t in range(STEPS)]
        summ += [f"== {name} ==",
                 f"R1: shape classes among steps 0..{STEPS}: {len(ids)}; among steps 1..{STEPS}: {len(set(seq[1:]))}; classes at steps 0..12: {seq[:13]}",
                 f"R1: period of the shape class from step 0: {period(seq, 0)}; from step 1: {period(seq, 1)}",
                 f"R2: phase of the first non-zero cell (eighths of a turn) at steps 0..16: {phases[:17]}; period from step 0: {period(phases, 0)}; from step 1: {period(phases, 1)}",
                 f"R1 and R2 together: period of (shape class, phase) from step 0: {period(list(zip(seq, phases)), 0)}; from step 1: {period(list(zip(seq, phases)), 1)}",
                 f"R2: exponent of sqrt 2 of the first non-zero cell (with E) at steps 0..6: {exps[:7]}",
                 f"R2: n(t+1) - 3 n(t) at steps 0..12: {rec[:13]}; values met at steps 0..{STEPS - 1} (value: steps): {dict(collections.Counter(rec))}", ""]
        txt.append(f"==== {name} ====")
        key0 = None
        for cid in sorted(reps):
            t, sh = reps[cid]
            A = array_of(sh)
            m, key = measures(A, key0, chirp)
            if cid == 0:
                key0 = key
                if key is not None:
                    m["R8_relations_same_as_step_0"] = "this is the shape of step 0"
            ph = collections.Counter(a for _, a, _ in sh); ex = collections.Counter(n for _, _, n in sh)   # R11
            m["R11_cells_by_phase_relative_to_the_first_cell_eighths"] = " ".join(f"{k}:{v}" for k, v in sorted(ph.items()))
            m["R11_cells_by_exponent_of_sqrt2_relative_to_the_first_cell"] = " ".join(f"{k}:{v}" for k, v in sorted(ex.items()))
            steps_with = [s for s, x in enumerate(seq) if x == cid]
            row = collections.OrderedDict([("run", name), ("shape_class", cid), ("first_step", t), ("steps_with_this_shape", len(steps_with)),
                                           ("first_steps_with_this_shape", " ".join(map(str, steps_with[:6])))])
            row.update(m); table.append(row)
            txt.append(f"-- shape class {cid}: first met at step {t}; steps with this shape {len(steps_with)} (first ones {steps_with[:6]}) --")
            txt += [f"   {k}: {v}" for k, v in m.items()]
        txt.append("")
        print(time.strftime("%H:%M:%S"), "done", name, flush=True)
    per_step.close()
    open(os.path.join(OUT, "shapes_summary.txt"), "w").write("\n".join(summ) + "\n")
    open(os.path.join(OUT, "shape_measures.txt"), "w").write("\n".join(txt) + "\n")
    cols = list(table[0].keys())
    with open(os.path.join(OUT, "shape_measures.tsv"), "w") as f:
        f.write("\t".join(cols) + "\n")
        for row in table:
            f.write("\t".join(str(row[c]) for c in cols) + "\n")
    open(os.path.join(OUT, "freedom_counts.txt"), "w").write("\n".join(freedom()) + "\n")
    print(time.strftime("%Y-%m-%d %H:%M:%S"), "all done", flush=True)


if __name__ == "__main__":
    if len(sys.argv) == 2 and sys.argv[1] == "run":
        main()
    else:
        raise SystemExit("usage: run")
