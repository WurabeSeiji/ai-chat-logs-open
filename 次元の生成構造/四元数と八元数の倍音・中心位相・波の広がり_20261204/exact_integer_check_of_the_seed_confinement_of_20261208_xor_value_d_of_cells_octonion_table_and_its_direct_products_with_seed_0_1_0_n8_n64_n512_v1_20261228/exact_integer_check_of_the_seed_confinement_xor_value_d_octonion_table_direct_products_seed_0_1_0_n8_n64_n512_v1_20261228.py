#!/usr/bin/env python3
"""Exact integer check of the seed confinement result of 2026-12-08.

Definition (fixed before this program was written):
  定義_種の閉じ込め（12月8日）を整数の厳密計算で確かめる_N8_N64_N512_プログラムを書く前に固定_20261228.md

Initial value: 10000 * M0 + e(0,1,0), where M0 is the Cayley-Dickson octonion
table (N = 8), O8 x O8 (N = 64) or O8 x O8 x O8 (N = 512).
One step: Tri(T)_ijk = sum_pqr (T_ipq * T_qjr) * T_rpk, product in the order of
the formula, Python integers only (no rounding, no division, no normalization).

Usage:
  python3 <this file> --detached      (runs all three cases, detached)
  python3 <this file>                 (runs in the foreground)
"""
import hashlib
import os
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
RESULTS = HERE / "results"
LOGS = HERE / "logs"

SEED_SCALE = 10000          # the seed is 1/10000; everything is multiplied by 10000
SEED_CELL = (0, 1, 0)
CASES = [                   # (name, N, number of O8 factors, last step) fixed before running
    ("n8_O8", 8, 1, 11),
    ("n64_O8xO8", 64, 2, 8),
    ("n512_O8xO8xO8", 512, 3, 1),
]


def log(msg):
    line = time.strftime("%Y-%m-%d %H:%M:%S ") + msg
    with open(LOGS / "run_log.txt", "a") as f:
        f.write(line + "\n")
    print(line, flush=True)


# ---- initial value (same formulas as cd_mul / make_cd_table_flat / kron_tables of bigexp_v0_1)
def cd_mul(x, y):
    n = len(x)
    if n == 1:
        return [x[0] * y[0]]
    h = n // 2
    a, b, c, d = x[:h], x[h:], y[:h], y[h:]

    def conj(v):
        return [v[0]] + [-t for t in v[1:]]

    ac = cd_mul(a, c)
    db = cd_mul(conj(d), b)
    da = cd_mul(d, a)
    bc = cd_mul(b, conj(c))
    return [ac[i] - db[i] for i in range(h)] + [da[i] + bc[i] for i in range(h)]


def cd_table(n):
    t = {}
    for a in range(n):
        ea = [0] * n
        ea[a] = 1
        for b in range(n):
            eb = [0] * n
            eb[b] = 1
            prod = cd_mul(ea, eb)
            for c in range(n):
                if prod[c] != 0:
                    t[(a, b, c)] = prod[c]
    return t


def kron(ta, tb, nb):
    out = {}
    for (i1, j1, k1), va in ta.items():
        for (i2, j2, k2), vb in tb.items():
            out[(i1 * nb + i2, j1 * nb + j2, k1 * nb + k2)] = va * vb
    return out


def initial_table(factors):
    o8 = cd_table(8)
    t = o8
    for _ in range(factors - 1):
        t = kron(t, o8, 8)
    return t


# ---- one step of Tri, exact
def tri(T):
    by_first = {}
    by_first_two = {}
    for (a, b, c), v in T.items():
        by_first.setdefault(a, []).append((b, c, v))
        by_first_two.setdefault((a, b), []).append((c, v))
    out = {}
    for (i, p, q), t1 in T.items():
        row = by_first.get(q)
        if row is None:
            continue
        for (j, r, t2) in row:
            lst = by_first_two.get((r, p))
            if lst is None:
                continue
            t12 = t1 * t2                      # (T_ipq * T_qjr)
            for (k, t3) in lst:
                key = (i, j, k)
                out[key] = out.get(key, 0) + t12 * t3   # ... * T_rpk
    reached_zero = [key for key, v in out.items() if v == 0]
    for key in reached_zero:
        del out[key]
    return out, reached_zero


def state_hash(T):
    h = hashlib.sha256()
    for key in sorted(T):
        v = T[key]
        h.update(("%d,%d,%d," % key).encode())
        h.update(b"-" if v < 0 else b"+")
        a = abs(v)
        h.update(a.to_bytes((a.bit_length() + 7) // 8 or 1, "big"))
        h.update(b";")
    return h.hexdigest()


def d_of(key):
    return key[0] ^ key[1] ^ key[2]


# ---- the sets stated on 2026-12-08
def expected_step1_d1(N):
    s = set()
    for j in range(N):
        s.add((0, j, j ^ 1))
    for i in range(N):
        s.add((i, 1, i))
        s.add((i, i ^ 1, 0))
    return s


def expected_d1_rule_n8():
    s = set()
    for i in range(8):
        for j in range(8):
            I, J = i // 2, j // 2
            if I == 0 or J == 0 or I == J:
                s.add((i, j, i ^ j ^ 1))
    return s


def expected_d1_rule_n64():
    s = set()
    for i in range(64):
        for j in range(64):
            i1, i2, j1, j2 = i // 8, i % 8, j // 8, j % 8
            I2, J2 = i2 // 2, j2 // 2
            if I2 == 0 or J2 == 0 or I2 == J2:
                s.add((i, j, i ^ j ^ 1))
            elif (i1 == 0 and j1 != 0) or (i1 == j1 and i1 != 0):
                s.add((i, j, i ^ j ^ 1))
    return s


def main():
    RESULTS.mkdir(exist_ok=True)
    LOGS.mkdir(exist_ok=True)
    log("start; python %s; program sha256 %s" % (
        sys.version.split()[0], hashlib.sha256(Path(__file__).read_bytes()).hexdigest()))
    checks = open(RESULTS / "checks.tsv", "w")
    checks.write("case\tstep\tcheck\texpected\tfound\tcells_only_in_expected\tcells_only_in_found\tresult\n")
    counts = open(RESULTS / "counts_per_step.tsv", "w")
    counts.write("case\tN\tstep\tcells_not_zero\td0\td1\td_2_or_more\treached_but_sum_zero_d0\t"
                 "reached_but_sum_zero_d1\treached_but_sum_zero_d_2_or_more\tmax_bits\tmin_bits_d0\t"
                 "min_bits_d1\tstate_sha256\tseconds_for_this_step\n")

    def check(case, step, name, expected, found, only_e="", only_f=""):
        ok = "same" if expected == found and only_e in ("", 0) and only_f in ("", 0) else "NOT same"
        checks.write("%s\t%d\t%s\t%s\t%s\t%s\t%s\t%s\n" % (case, step, name, expected, found, only_e, only_f, ok))
        checks.flush()
        log("check %s step %d %s: expected %s found %s -> %s" % (case, step, name, expected, found, ok))

    for case, N, factors, last_step in CASES:
        log("case %s: build initial value" % case)
        M0 = initial_table(factors)
        # C0: one entry per (i, j), at k = i xor j
        bad = sum(1 for key in M0 if d_of(key) != 0)
        check(case, 0, "C0_cells_of_M0", N * N, len(M0))
        check(case, 0, "C0_cells_of_M0_with_d_not_0", 0, bad)
        check(case, 0, "C0_values_of_M0_other_than_plus_minus_1", 0, sum(1 for v in M0.values() if v not in (1, -1)))
        T = {key: SEED_SCALE * v for key, v in M0.items()}
        T[SEED_CELL] = T.get(SEED_CELL, 0) + 1
        reached_zero = []
        for step in range(0, last_step + 1):
            t0 = time.time()
            if step > 0:
                T, reached_zero = tri(T)
            dt = time.time() - t0
            n_d = [0, 0, 0]
            minbits = [None, None]
            maxbits = 0
            for key, v in T.items():
                dd = d_of(key)
                bl = abs(v).bit_length()
                maxbits = max(maxbits, bl)
                if dd <= 1:
                    n_d[dd] += 1
                    if minbits[dd] is None or bl < minbits[dd]:
                        minbits[dd] = bl
                else:
                    n_d[2] += 1
            rz = [0, 0, 0]
            for key in reached_zero:
                rz[min(d_of(key), 2)] += 1
            counts.write("%s\t%d\t%d\t%d\t%d\t%d\t%d\t%d\t%d\t%d\t%d\t%s\t%s\t%s\t%.1f\n" % (
                case, N, step, len(T), n_d[0], n_d[1], n_d[2], rz[0], rz[1], rz[2], maxbits,
                minbits[0], minbits[1], state_hash(T), dt))
            counts.flush()
            with open(RESULTS / ("cells_%s_step_%02d.tsv" % (case, step)), "w") as f:
                f.write("i\tj\tk\td\tsign\tbits_of_the_integer\n")
                for key in sorted(T):
                    v = T[key]
                    f.write("%d\t%d\t%d\t%d\t%s\t%d\n" % (key[0], key[1], key[2], d_of(key),
                                                         "-" if v < 0 else "+", abs(v).bit_length()))
            with open(RESULTS / ("reached_but_sum_zero_%s_step_%02d.tsv" % (case, step)), "w") as f:
                f.write("i\tj\tk\td\n")
                for key in sorted(reached_zero):
                    f.write("%d\t%d\t%d\t%d\n" % (key[0], key[1], key[2], d_of(key)))
            log("case %s step %d: cells %d (d0 %d, d1 %d, d>=2 %d), reached but zero %s, max bits %d, %.1f s" % (
                case, step, len(T), n_d[0], n_d[1], n_d[2], rz, maxbits, dt))
            # checks
            check(case, step, "C1_cells_with_d_2_or_more", 0, n_d[2])
            d1 = {key for key in T if d_of(key) == 1}
            if step == 1:
                e = expected_step1_d1(N)
                check(case, step, "C2_d1_cells_equal_the_three_sets_3N_minus_2", len(e), len(d1), len(e - d1), len(d1 - e))
                check(case, step, "C2_number_3N_minus_2", 3 * N - 2, len(d1))
            if step >= 2 and N == 8:
                check(case, step, "C3_d0_cells", 64, n_d[0])
                check(case, step, "C3_d1_cells", 40, n_d[1])
                e = expected_d1_rule_n8()
                check(case, step, "C4_d1_cells_equal_the_rule_I0_or_J0_or_I_eq_J", len(e), len(d1), len(e - d1), len(d1 - e))
            if step >= 2 and N == 64:
                check(case, step, "C3_d0_cells", 4096, n_d[0])
                check(case, step, "C3_d1_cells", 2896, n_d[1])
                e = expected_d1_rule_n64()
                check(case, step, "C5_d1_cells_equal_the_rule_inner_pairs_and_14_outer_cells", len(e), len(d1), len(e - d1), len(d1 - e))
        del T, M0
    checks.close()
    counts.close()
    with open(HERE / "sha256.tsv", "w") as f:
        f.write("sha256\tfile\n")
        for p in sorted(HERE.rglob("*")):
            if p.is_file() and p.name not in ("sha256.tsv", "run_log.txt", "stdout_and_stderr.txt"):
                f.write("%s\t%s\n" % (hashlib.sha256(p.read_bytes()).hexdigest(), p.relative_to(HERE)))
    log("finished")


if __name__ == "__main__":
    if "--detached" in sys.argv:
        LOGS.mkdir(exist_ok=True)
        if os.fork() > 0:
            sys.exit(0)
        os.setsid()
        if os.fork() > 0:
            os._exit(0)
        fd = os.open(str(LOGS / "stdout_and_stderr.txt"), os.O_WRONLY | os.O_CREAT | os.O_APPEND, 0o644)
        os.dup2(fd, 1)
        os.dup2(fd, 2)
        os.close(0)
    main()
