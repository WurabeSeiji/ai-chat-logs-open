#!/usr/bin/env python3
"""Analysis of the saved states of the 7 runs of 2026-12-26 at N = 8 (5 sets made from 2x2x2 states, 2 files with plate
phases placed by a quadratic rule).  The program only READS saved state files and tables.  It does not compute Tri and
does not advance any state.  All arithmetic is exact (integers; cells are i^a (1+i)^n, checked while reading).

Outputs (results/):
  shapes_per_step.tsv         for every run and every step: shape class (state with the common factor taken out),
                              phase (in eighths of a turn) and exponent (of sqrt 2, with E) of the first non-zero cell
  shapes_summary.txt          number of shape classes, their period, sequence of the phase of the common factor
  shape_classes.txt           for every distinct shape of every run: counts, sizes by index of each slot, symmetry under
                              exchange of the three slots, commuting pairs of plates, form of S = sum of M_p^2,
                              relation of the plates to the plates of step 0, relations between pairs of plates
  freedom_counts.txt          counts read from the two tables of the day (table of S for 1,024 pairs (c, b); 2x2x2 enumeration)
Usage: python3 <this file> run     (start it detached with start_detached_20261226.py)
"""
import collections, hashlib, itertools, os, sys, time
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
F = os.path.dirname(HERE)
RUN5 = os.path.join(F, "run_n8_complex_initial_value_sets_5_sets_bitexact_v1_1_no_normalization_1000_steps_all_states_saved_20261226", "runs")
RUN2 = os.path.join(F, "run_n8_chirp_phase_plates_2_files_bitexact_v1_1_no_normalization_1000_steps_all_states_saved_20261226", "runs")
TABLE_S = os.path.join(F, "chirp_phase_plates_n8_twisted_shift_c8_equals_i_table_of_s_for_all_c_b_mod_32_and_initial_values_20261226", "results", "table_of_s_for_all_c_b.tsv")
ENUM = os.path.join(F, "exact_cells_8_phases_times_power_of_2_enumeration_of_2x2x2_states_closed_under_tri_20261226", "results", "states_kept_never_fail_not_all_zero_not_real_equivalent.tsv")
RUNS = [(RUN5, n) for n in ("set_1_real_control_array_1", "set_2_shape_period_1_phase_fixed", "set_3_shape_period_2_phase_period_8",
                            "set_4_cells_of_different_sizes", "set_5_zero_cells_at_the_end_of_the_2x2x2_enumeration")] + \
       [(RUN2, n) for n in ("chirp_c_1_b_3_moving_pattern", "chirp_c_1_b_15_control_pattern_does_not_move")]
N = 8
STEPS = 1000
OUT = os.path.join(HERE, "results")


def part(m, e):
    """One part (real or imaginary) of a cell: None if zero, else (sign, exponent of 2).  Stored value is 0.1 (binary) x 2^e."""
    if m == "0":
        assert e == "0"; return None
    neg = m.startswith("-"); body = m[1:] if neg else m
    assert body == "0.8@0", "mantissa with more than 1 bit: " + m
    return (-1 if neg else 1, int(e) - 1)


def read_state(path):
    """Returns (tau, E, cells); cells[(i, j, k)] = (a8, n): value = exp(i pi a8 / 4) * sqrt(2)^n * 2^E."""
    head = {}; cells = {}
    with open(path) as f:
        for line in f:
            t = line.split()
            if not t or t[0] == "#":
                continue
            if t[0] in ("N", "PREC_BITS", "TAU", "E_DEC", "NZ", "FORMAT"):
                head[t[0]] = t[1]; continue
            pos = (int(t[0]), int(t[1]), int(t[2]))
            re = part(t[3], t[4]); im = part(t[5], t[6]) if len(t) == 7 else None
            assert len(t) in (5, 7) and (re or im)
            if re and im:
                assert re[1] == im[1], "real and imaginary parts of different sizes"
                a8 = {(1, 1): 1, (-1, 1): 3, (-1, -1): 5, (1, -1): 7}[(re[0], im[0])]; n = 2 * re[1] + 1
            elif re:
                a8 = 0 if re[0] > 0 else 4; n = 2 * re[1]
            else:
                a8 = 2 if im[0] > 0 else 6; n = 2 * im[1]
            cells[pos] = (a8, n)
    assert int(head["N"]) == N and int(head["NZ"]) == len(cells)
    return int(head["TAU"]), int(head["E_DEC"]), cells


def shape_of(cells):
    """State with the common factor taken out: every cell divided by the first non-zero cell (subtraction of phase and exponent)."""
    keys = sorted(cells); a0, n0 = cells[keys[0]]
    return tuple((k, (cells[k][0] - a0) % 8, cells[k][1] - n0) for k in keys), keys[0], a0, n0


def unit(a8, k):
    """exp(i pi a8/4) sqrt(2)^k for k >= 0 with a8 = k mod 2, as an exact Gaussian integer (python complex with integer parts)."""
    assert k >= 0 and (a8 - k) % 2 == 0
    z = 1
    for _ in range(k):
        z = z * (1 + 1j)
    return z * (1, 1j, -1, -1j)[((a8 - k) // 2) % 4]


def array_of(shape):
    """The shape as an array of exact Gaussian integers.  All cells are multiplied by one common number
    (sqrt 2 to the power -kmin and a phase of -kmin eighths) so that the smallest cell has size 1."""
    kmin = min(n for _, _, n in shape)
    A = np.zeros((N, N, N), dtype=complex)
    for (i, j, k), a8, n in shape:
        A[i, j, k] = unit((a8 - kmin) % 8, n - kmin)
    return A


def same_up_to_factor(A, B):
    """True if A = c B for one number c (exact test by cross multiplication with one non-zero cell of B)."""
    if (A != 0).sum() != (B != 0).sum() or not np.array_equal(A != 0, B != 0):
        return False
    if not (B != 0).any():          # both are zero (the masks agree)
        return True
    idx = tuple(np.argwhere(B != 0)[0])
    return bool(np.array_equal(A * B[idx], B * A[idx]))


def matrix_C():
    C = np.zeros((N, N), dtype=complex)
    for k in range(N):
        C[(k + 1) % N, k] = 1j if k == N - 1 else 1
    return C


def describe(z):
    """A Gaussian integer of the form i^a (1+i)^n written as phase in eighths of a turn and exponent of sqrt 2; else the number itself."""
    re, im = int(round(z.real)), int(round(z.imag))
    if re == 0 and im == 0:
        return "0"
    m = re * re + im * im
    if m & (m - 1) == 0 and (re == 0 or im == 0 or abs(re) == abs(im)):
        n = m.bit_length() - 1
        if re != 0 and im != 0:
            a8 = {(1, 1): 1, (-1, 1): 3, (-1, -1): 5, (1, -1): 7}[(re > 0) - (re < 0), (im > 0) - (im < 0)]
        elif im == 0:
            a8 = 0 if re > 0 else 4
        else:
            a8 = 2 if im > 0 else 6
        return f"phase {a8}/8 x sqrt2^{n}"
    return f"({re}{im:+d}i) not of the form"


def analyse_shape(A, A0, chirp):
    """A: array of the shape (complex with integer parts); A0: array of the shape of step 0 of the same run."""
    L = []
    nz = A != 0
    L.append(f"cells not zero: {int(nz.sum())} of 512")
    sq = (A.real ** 2 + A.imag ** 2)
    for s in range(3):
        other = tuple(x for x in range(3) if x != s)
        L.append(f"slot {s + 1}: cells not zero by index {[int(v) for v in nz.sum(axis=other)]}; sum of |cell|^2 by index (unit: smallest cell of this shape) {[int(v) for v in sq.sum(axis=other)]}")
    sym = []
    for perm in itertools.permutations(range(3)):
        B = A.transpose(perm)
        sym.append(f"{''.join(str(x + 1) for x in perm)}: {'same' if same_up_to_factor(B, A) else ('conjugate' if same_up_to_factor(np.conj(B), A) else 'different')}")
    L.append("exchange of the slots (the state with slots in this order against the state itself, up to one common factor): " + "; ".join(sym))
    M = [A[:, p, :] for p in range(N)]; M0 = [A0[:, p, :] for p in range(N)]
    comm = sum(1 for p in range(N) for q in range(p + 1, N) if np.array_equal(M[p] @ M[q], M[q] @ M[p]))
    L.append(f"plates M_p = (cells with second index p): pairs that commute {comm} of 28")
    S = sum(m @ m for m in M)
    snz = S != 0
    if not snz.any():
        L.append("S = sum of M_p^2: zero")
    else:
        mono = bool((snz.sum(axis=0) == 1).all() and (snz.sum(axis=1) == 1).all())
        scalar = bool(np.array_equal(S, S[0, 0] * np.eye(N)))
        vals = collections.Counter(describe(z) for z in S[snz])
        L.append(f"S = sum of M_p^2 (unit: smallest cell squared): entries not zero {int(snz.sum())}; a multiple of the identity: {scalar}; one entry in every row and column: {mono}; values of the entries: {dict(vals)}")
        if mono and not scalar:
            C = matrix_C(); P = np.eye(N, dtype=complex)
            for s in range(32):
                if same_up_to_factor(S, P):
                    L.append(f"  S = (a number) x C^{s}"); break
                P = C @ P
    rel = all(np.array_equal(M[p] @ M0[q], M[q] @ M0[p]) for p in range(N) for q in range(N))
    L.append(f"relation to step 0: M_p(this) M_q(step 0) = M_q(this) M_p(step 0) for all 64 (p, q): {rel}")
    if chirp:
        C = matrix_C(); pw = [np.eye(N, dtype=complex)]
        for _ in range(31):
            pw.append(C @ pw[-1])
        d = {}
        for p in range(N):
            for q in range(p + 1, N):
                hit = [x for x in range(32) if np.array_equal(M[q], pw[x] @ M[p])]
                d[(p, q)] = hit[0] if len(hit) == 1 else None
        L.append(f"M_q = C^d M_p: d for neighbours (p, p+1): {[d[(p, p + 1)] for p in range(N - 1)]}; d for all 28 pairs: {[d[k] for k in sorted(d)]}; distinct values of d among the 28 pairs: {len(set(d.values()))}; distinct values when d and 32 - d are counted as one: {len(set(min(v, 32 - v) for v in d.values() if v is not None))}; pairs with no d: {sum(v is None for v in d.values())}")
    L += relations(M)
    tot = A.sum(); tot2 = (A * A).sum()
    L.append(f"sum of all cells (unit: smallest cell): {int(round(tot.real))}{int(round(tot.imag)):+d}i; sum of the squares of all cells: {int(round(tot2.real))}{int(round(tot2.imag)):+d}i")
    return L


def relations(M):
    """Relation of two plates as the exact ratio R_pq = M_q M_p^(-1) (Gaussian rationals; no common factor is left in a ratio).
    Two pairs are counted as the same relation when their R are equal as matrices."""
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
    L = [f"plates with an inverse: {ninv} of {N}"]
    if ninv < N:
        L.append("relations M_q M_p^(-1): not defined for all pairs (some plate has no inverse)")
        return L
    key = {}
    for p in range(N):
        for q in range(N):
            if p != q:
                key[(p, q)] = str((dm[q] * inv[p]).to_Matrix().tolist())
    ids = {}
    def cid(k):
        return ids.setdefault(k, len(ids))
    ordered = {(p, q): cid(key[(p, q)]) for p in range(N) for q in range(p + 1, N)}
    merged = {}
    mid = {}
    for (p, q) in ordered:
        f = frozenset((key[(p, q)], key[(q, p)]))
        merged[(p, q)] = mid.setdefault(f, len(mid))
    L.append(f"relations R_pq = M_q M_p^(-1) for the 28 pairs p < q: distinct R {len(set(ordered.values()))}; distinct when R and its inverse are counted as one {len(set(merged.values()))}; "
             f"pairs in each class (R and inverse as one) {sorted(collections.Counter(merged.values()).values(), reverse=True)}")
    L.append(f"relation classes of the neighbours (p, p+1), R and inverse as one: {[merged[(p, p + 1)] for p in range(N - 1)]}; distinct among the 7 neighbours {len(set(merged[(p, p + 1)] for p in range(N - 1)))}")
    step = [key[(p, p + 1)] for p in range(N - 1)]
    L.append(f"change of the neighbour relation: R_(p+1,p+2) R_(p,p+1)^(-1) is the same matrix for all p (a fixed step): {len(set(str((dm[p + 2] * inv[p + 1] * dm[p] * inv[p + 1]).to_Matrix().tolist()) for p in range(N - 2))) == 1}")
    return L


def freedom():
    L = ["== table of S for the 1,024 pairs (c, b), plates C^(c p^2 + b p) =="]
    with open(TABLE_S) as f:
        head = f.readline().rstrip("\n").split("\t")
        rows = [dict(zip(head, line.rstrip("\n").split("\t"))) for line in f]
    kept = [r for r in rows if r["kind_of_S"] == "kept_form"]
    L.append(f"rows {len(rows)}; S of the kept form {len(kept)}; distinct lists of phases m among them {len(set(r['m'] for r in kept))}")
    by = collections.Counter((r["distinct_phases"], "moves (s != 0)" if r["s"] != "0" else "stays (s = 0)", f"|S| = sqrt2^{r['n']}") for r in kept)
    L.append("kept form by (number of distinct phases among the 8 plates, S with or without a shift, size of S): rows; distinct lists of phases")
    for k in sorted(by):
        lists = len(set(r["m"] for r in kept if (r["distinct_phases"], "moves (s != 0)" if r["s"] != "0" else "stays (s = 0)", f"|S| = sqrt2^{r['n']}") == k))
        L.append(f"   {k[0]} phases, {k[1]}, {k[2]}: {by[k]} rows; {lists} lists")
    L.append("rows with all 8 phases distinct and S of the kept form (c, b, m, a, n, s, distinct pair differences of 28):")
    for r in kept:
        if r["distinct_phases"] == "8":
            L.append(f"   ({r['c']}, {r['b']})  m = {r['m']}  a = {r['a']} n = {r['n']} s = {r['s']}  pair differences {r['distinct_pair_differences_of_28']}  neighbour differences {r['neighbour_differences']}")
    L.append("")
    L.append("== 2x2x2 enumeration: states kept 40 steps, not all zero, not equivalent to a real state ==")
    c = collections.Counter(); tot = 0
    with open(ENUM) as f:
        head = f.readline().rstrip("\n").split("\t")
        for line in f:
            r = dict(zip(head, line.rstrip("\n").split("\t"))); tot += 1
            tail = r["g8_tail"]; per = 1
            for p in (1, 2, 4, 8):
                if tail == (tail[:p] * (8 // p)):
                    per = p; break
            c[(r["stage"], "no zero cell at the end" if r["zeros_final"] == "0" else "zero cells at the end", "shape period " + r["period"], "phase period " + str(per))] += 1
    L.append(f"rows {tot}")
    for k in sorted(c):
        L.append(f"   stage {k[0]}, {k[1]}, {k[2]}, {k[3]}: {c[k]}")
    return L


def main():
    os.makedirs(OUT, exist_ok=True)
    print(time.strftime("%Y-%m-%d %H:%M:%S"), "start", flush=True)
    per_step = open(os.path.join(OUT, "shapes_per_step.tsv"), "w")
    per_step.write("run\ttau\tshape_class\tcells_not_zero\tfirst_cell_not_zero\tphase_of_the_first_cell_in_eighths\texponent_of_sqrt2_of_the_first_cell_with_E\tE_DEC\n")
    summ = []; cls_txt = []
    for base, name in RUNS:
        shapes = {}; reps = {}; seq = []; phases = []; exps = []
        for t in range(STEPS + 1):
            tau, E, cells = read_state(os.path.join(base, name, "states", f"state_tau_{t:06d}.tri2"))
            assert tau == t
            sh, first, a0, n0 = shape_of(cells)
            h = hashlib.sha256(repr(sh).encode()).hexdigest()
            if h not in shapes:
                shapes[h] = len(shapes); reps[shapes[h]] = (t, sh)
            seq.append(shapes[h]); phases.append(a0); exps.append(n0 + 2 * E)
            per_step.write(f"{name}\t{t}\t{shapes[h]}\t{len(cells)}\t{first[0]} {first[1]} {first[2]}\t{a0}\t{n0 + 2 * E}\t{E}\n")
        def period(x, start):
            for p in range(1, 65):
                if all(x[s] == x[s + p] for s in range(start, len(x) - p)):
                    return p
            return None
        rec = [exps[t + 1] - 3 * exps[t] for t in range(STEPS)]
        summ += [f"== {name} ==",
                 f"shape classes among steps 0..{STEPS}: {len(shapes)}; among steps 1..{STEPS}: {len(set(seq[1:]))}; sequence at steps 0..12: {seq[:13]}",
                 f"period of the shape class from step 1: {period(seq, 1)}; from step 0: {period(seq, 0)}",
                 f"phase of the first non-zero cell (eighths of a turn) at steps 0..16: {phases[:17]}; period from step 1: {period(phases, 1)}",
                 f"period of (shape class, phase) from step 1: {period(list(zip(seq, phases)), 1)}",
                 f"exponent of sqrt 2 of the first non-zero cell (with E) at steps 0..6: {exps[:7]}",
                 f"n(t+1) - 3 n(t) at steps 0..12: {rec[:13]}; values met at steps 1..{STEPS - 1} (value: steps): {dict(collections.Counter(rec[1:]))}", ""]
        A0 = array_of(reps[0][1])
        cls_txt.append(f"==== {name} ====")
        for cid in sorted(reps):
            t, sh = reps[cid]
            steps_with = [s for s, x in enumerate(seq) if x == cid]
            cls_txt.append(f"-- shape class {cid}: first met at step {t}; steps with this shape {len(steps_with)} (first ones {steps_with[:6]}) --")
            cls_txt += ["   " + x for x in analyse_shape(array_of(sh), A0, name.startswith("chirp"))]
            ph = collections.Counter(a for _, a, _ in sh); ex = collections.Counter(n for _, _, n in sh)
            cls_txt.append(f"   cells by phase relative to the first cell (eighths: cells) {dict(sorted(ph.items()))}; by exponent of sqrt 2 relative to the first cell {dict(sorted(ex.items()))}")
        cls_txt.append("")
        print(time.strftime("%H:%M:%S"), "done", name, flush=True)
    per_step.close()
    open(os.path.join(OUT, "shapes_summary.txt"), "w").write("\n".join(summ) + "\n")
    open(os.path.join(OUT, "shape_classes.txt"), "w").write("\n".join(cls_txt) + "\n")
    open(os.path.join(OUT, "freedom_counts.txt"), "w").write("\n".join(freedom()) + "\n")
    print(time.strftime("%Y-%m-%d %H:%M:%S"), "all done", flush=True)


if __name__ == "__main__":
    if len(sys.argv) > 1 and sys.argv[1] == "run":
        main()
    else:
        raise SystemExit("usage: run")
