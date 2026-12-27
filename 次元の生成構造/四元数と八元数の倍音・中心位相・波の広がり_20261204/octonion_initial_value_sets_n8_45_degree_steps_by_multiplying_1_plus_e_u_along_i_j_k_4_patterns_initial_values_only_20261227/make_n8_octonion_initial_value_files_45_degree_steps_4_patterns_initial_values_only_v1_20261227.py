#!/usr/bin/env python3
"""八元数のセルの初期値（N = 8、どの軸に沿っても 45 度ずつ進む置き方、4 パターン）を作り、数える。v1、2026-12-27

定義は同じフォルダの「定義_八元数の初期値_N8_45度ずつ進む置き方_4パターン_初期値のみ_20261227.md」。
初期値を作るだけ。Tri の演算はしない。走行系は動かさない。値は全部 Python の整数（丸め無し）。
出力は init/、counts/、make_log.txt、sha256.tsv（すでにあれば上書きせずに止まる）。
使い方（このフォルダで）: python3 -B このファイル"""
import hashlib, sys, time
from collections import Counter
from fractions import Fraction
from math import gcd
from pathlib import Path
HERE = Path(__file__).resolve().parent
N = 8; PREC = 576
PATTERNS = [("pattern_1_left_strides_1_1_1", "left", (1, 1, 1)), ("pattern_2_left_strides_1_2_4", "left", (1, 2, 4)),
            ("pattern_3_left_strides_3_5_6", "left", (3, 5, 6)), ("pattern_4_right_strides_1_1_1", "right", (1, 1, 1))]
LOG = []
def say(*a):
    s = " ".join(str(x) for x in a); LOG.append(s); print(s, flush=True)

def qmul(a, b):
    a0, a1, a2, a3 = a; b0, b1, b2, b3 = b
    return (a0*b0 - a1*b1 - a2*b2 - a3*b3, a0*b1 + a1*b0 + a2*b3 - a3*b2, a0*b2 - a1*b3 + a2*b0 + a3*b1, a0*b3 + a1*b2 - a2*b1 + a3*b0)
def qconj(a): return (a[0], -a[1], -a[2], -a[3])
def omul(x, y):  # (a, b)(c, d) = (ac - conj(d) b, d a + b conj(c))
    a, b = tuple(x[:4]), tuple(x[4:]); c, d = tuple(y[:4]), tuple(y[4:])
    return tuple(p - q for p, q in zip(qmul(a, c), qmul(qconj(d), b))) + tuple(p + q for p, q in zip(qmul(d, a), qmul(b, qconj(c))))
ONE = (1, 0, 0, 0, 0, 0, 0, 0)
def factor(u): return tuple(1 if x in (0, u) else 0 for x in range(8))  # 1 + e_u
def dot(x, y): return sum(p * q for p, q in zip(x, y))
def cells_of(side, strides):
    C = {}; G = {}
    for i in range(N):
        for j in range(N):
            for k in range(N):
                y = ONE
                for count, s in zip((i, j, k), strides):
                    for n in range(1, count + 1):
                        f = factor(((n - 1) * s) % 7 + 1)
                        y = omul(f, y) if side == "left" else omul(y, f)
                g = 0
                for v in y: g = gcd(g, abs(v))
                C[(i, j, k)] = tuple(v // g for v in y); G[(i, j, k)] = g
    return C, G

def token(v):  # 走行系の書き方: 仮数 0.<16 進>@0（最上位の桁が 8..f、末尾の 0 は除く）と指数（値のビット数）
    if v == 0: return "0 0"
    a = abs(v); L = a.bit_length(); d = format(a << ((4 - L % 4) % 4), "x").rstrip("0")
    return ("-0." if v < 0 else "0.") + d + f"@0 {L}"

def main():
    for d in ("init", "counts"):
        if (HERE / d).exists(): print(f"the folder {d} exists already; nothing is overwritten; stopped"); return 1
    say(f"made {time.strftime('%Y-%m-%d %H:%M:%S')} by {Path(__file__).name}")
    (HERE / "init").mkdir(); (HERE / "counts").mkdir(); summ = []
    order = [(i, j, k) for i in range(N) for j in range(N) for k in range(N)]
    for name, side, strides in PATTERNS:
        say(f"== {name}: {side} multiplication, strides (s_i, s_j, s_k) = {strides} ==")
        C, G = cells_of(side, strides)
        gs = Counter(G.values()); pow2 = all(g & (g - 1) == 0 for g in gs)
        say(f"   1 divisors g (value: cells): {dict(sorted(gs.items()))}; all powers of 2: {pow2}")
        if not pow2: say("   a divisor is not a power of 2; no file written; stopped"); return 1
        norms = Counter(dot(C[c], C[c]) for c in order); absv = sorted({abs(v) for c in order for v in C[c]})
        say(f"   2 sums of squares (value: cells): {dict(sorted(norms.items()))}; absolute values of the parts: {absv}")
        res3 = []; res4 = []
        for ax, nm in enumerate("ijk"):
            ok = 0; wrap = Counter()
            for c in order:
                nb = list(c); nb[ax] = (c[ax] + 1) % N; nb = tuple(nb); d = dot(C[c], C[nb]); n2 = dot(C[c], C[c]) * dot(C[nb], C[nb])
                if c[ax] < N - 1: ok += d > 0 and 2 * d * d == n2
                else: wrap[(str(Fraction(d * d, n2)), "+" if d > 0 else ("-" if d < 0 else "0"))] += 1
            res3.append(f"{nm}: {ok} of {N * N * (N - 1)}"); res4.append(f"{nm}: " + ", ".join(f"cos^2 {k[0]} sign {k[1]}: {v}" for k, v in sorted(wrap.items())))
        say(f"   3 pairs of neighbours inside the range with exactly 45 degrees: " + "; ".join(res3))
        say(f"   4 pairs across the end (index 7 and index 0), 64 for each direction: " + "; ".join(res4))
        vals = Counter(C[c] for c in order); up = len({max(v, tuple(-x for x in v)) for v in vals})
        say(f"   5 different values: {len(vals)} of 512; sizes of the groups of cells with the same value (size: groups): {dict(sorted(Counter(vals.values()).items()))}; different values when v and -v are counted as one: {up}")
        shifts = [(a, b, c) for a in range(N) for b in range(N) for c in range(N) if (a, b, c) != (0, 0, 0)
                  and all(C[((i + a) % N, (j + b) % N, (k + c) % N)] == C[(i, j, k)] for (i, j, k) in order)]
        say(f"   6 cyclic shifts (di, dj, dk) other than (0,0,0) that leave the whole state the same: {len(shifts)} {shifts[:8]}")
        pure = sum(C[c][0] == 0 for c in order); real = sum(all(v == 0 for v in C[c][1:]) for c in order)
        say(f"   7 cells with real part 0: {pure}; cells that are real: {real}")
        (HERE / "counts" / f"cells_{name}.tsv").write_text("i\tj\tk\tdivided_by_g\t" + "\t".join(f"part_{x}" for x in range(8)) + "\tsum_of_squares\n" +
            "".join(f"{c[0]}\t{c[1]}\t{c[2]}\t{G[c]}\t" + "\t".join(str(v) for v in C[c]) + f"\t{dot(C[c], C[c])}\n" for c in order))
        head = ["# TRI_BIGEXP_STATE_V1", "# MANTISSA_FULL_LIMBS 1", f"N {N}", f"PREC_BITS {PREC}", "TAU 0", "E_DEC 0", f"NZ {len(order)}", "FORMAT BIGEXP_OCTONION_HEX"]
        (HERE / "init" / f"{name}.tri2").write_text("\n".join(head + [" ".join([str(c[0]), str(c[1]), str(c[2])] + [token(v) for v in C[c]]) for c in order]) + "\n")
        summ.append("\t".join([name, side, " ".join(map(str, strides)), str(dict(sorted(gs.items()))), str(dict(sorted(norms.items()))), " ".join(map(str, absv)),
                               " | ".join(res3), " | ".join(res4), str(len(vals)), str(up), str(len(shifts)), str(pure), str(real)]))
    (HERE / "counts" / "summary.tsv").write_text("name\tmultiplication\tstrides_i_j_k\tdivisors_g\tsums_of_squares\tabsolute_values_of_the_parts\tneighbours_with_exactly_45_degrees\tpairs_across_the_end\tdifferent_values\tdifferent_values_up_to_sign\tshifts_that_leave_the_state_the_same\tcells_with_real_part_0\tcells_that_are_real\n" + "\n".join(summ) + "\n")
    (HERE / "make_log.txt").write_text("\n".join(LOG) + "\n")
    files = sorted(p for p in HERE.rglob("*") if p.is_file() and p.name not in ("sha256.tsv", ".DS_Store") and "__pycache__" not in p.parts)
    (HERE / "sha256.tsv").write_text("".join(f"{hashlib.sha256(p.read_bytes()).hexdigest()}\t{p.relative_to(HERE)}\n" for p in files))
    return 0

if __name__ == "__main__":
    sys.exit(main())
