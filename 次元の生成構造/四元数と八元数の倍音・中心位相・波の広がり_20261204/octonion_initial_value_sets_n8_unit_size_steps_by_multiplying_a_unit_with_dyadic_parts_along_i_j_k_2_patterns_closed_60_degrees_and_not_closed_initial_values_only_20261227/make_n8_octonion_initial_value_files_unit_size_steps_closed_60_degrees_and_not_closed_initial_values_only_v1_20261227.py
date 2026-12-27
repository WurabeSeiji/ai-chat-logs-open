#!/usr/bin/env python3
"""八元数のセルの初期値（N = 8、大きさ 1 のまま回す置き方、閉じる 60 度と閉じない約 20.4 度の 2 パターン）を作り、数える。v1、2026-12-27

定義は同じフォルダの「定義_八元数の初期値_N8_大きさ1のまま回す置き方_閉じる60度と閉じない約20度_2パターン_初期値のみ_20261227.md」。
同じ日の 45 度の初期値のプログラム v1 を元にした。初期値を作るだけ。Tri の演算はしない。走行系は動かさない。
値は「整数の分子 8 個と、2 のべき乗の分母の指数」で持つ（丸め無し、割り算無し）。
出力は init/、counts/、make_log.txt、sha256.tsv（すでにあれば上書きせずに止まる）。
使い方（このフォルダで）: python3 -B このファイル"""
import hashlib, sys, time
from collections import Counter
from fractions import Fraction
from pathlib import Path
HERE = Path(__file__).resolve().parent
N = 8; PREC = 576
# 名前、分母の指数 m（g = a / 2^m）、実数部 a_0、軸 i・j・k の虚数部 (a_1..a_7)
PATTERNS = [
    ("pattern_1_closed_60_degrees", 1, 1, ((1, 1, 1, 0, 0, 0, 0), (0, 0, 0, 1, 1, 1, 0), (1, -1, 0, 0, 0, 0, 1))),
    ("pattern_2_not_closed_cos_15_over_16", 4, 15, ((5, 2, 1, 1, 0, 0, 0), (0, 0, 1, -1, 5, 2, 0), (0, 1, -2, 0, 0, 1, 5))),
]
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
def dot(x, y): return sum(p * q for p, q in zip(x, y))
def reduce(num, e):  # 値 = num / 2^e を、分子のどれかが奇数になるまで約分する（2 で割り切れるときだけ）
    while e > 0 and all(v % 2 == 0 for v in num): num = tuple(v // 2 for v in num); e -= 1
    return num, e
def frac(num, e): return tuple(Fraction(v, 2 ** e) for v in num)

def cells_of(m, gs):
    C = {}
    for i in range(N):
        for j in range(N):
            for k in range(N):
                y = ONE; e = 0
                for count, g in zip((i, j, k), gs):
                    for _ in range(count): y = omul(g, y); e += m
                C[(i, j, k)] = reduce(y, e)
    return C

def token(v, e):  # 走行系の書き方: 仮数 0.<16 進>@0（最上位の桁が 8..f、末尾の 0 は除く）と指数（分子のビット数 - 分母の指数）
    if v == 0: return "0 0"
    a = abs(v); L = a.bit_length(); d = format(a << ((4 - L % 4) % 4), "x").rstrip("0")
    return ("-0." if v < 0 else "0.") + d + f"@0 {L - e}"
def read_token(mt, et):  # 走行系の読み方（set_from_hex_tokens）と同じ規則で厳密な分数に戻す
    if mt == "0": return Fraction(0)
    neg = mt.startswith("-"); body = mt.lstrip("-"); mant, ex16 = body.split("@"); ip, fp = mant.split(".")
    val = Fraction(int(ip + fp, 16)) * Fraction(16) ** (int(ex16) - len(fp)) * Fraction(2) ** int(et)
    return -val if neg else val

def main():
    for d in ("init", "counts"):
        if (HERE / d).exists(): print(f"the folder {d} exists already; nothing is overwritten; stopped"); return 1
    say(f"made {time.strftime('%Y-%m-%d %H:%M:%S')} by {Path(__file__).name}")
    order = [(i, j, k) for i in range(N) for j in range(N) for k in range(N)]
    out = []; summ = []
    for name, m, a0, ims in PATTERNS:
        say(f"== {name}: left multiplication by g = (a_0 + imaginary part) / 2^{m}, a_0 = {a0} ==")
        gs = [(a0,) + tuple(im) for im in ims]; D = 2 ** m
        sq = [dot(g, g) for g in gs]; orth = [dot(ims[p], ims[q]) for p, q in ((0, 1), (0, 2), (1, 2))]
        say(f"   1a sums of squares of the three g (must be {4 ** m}): {sq}; inner products of the imaginary parts i-j, i-k, j-k (must be 0): {orth}")
        if sq != [4 ** m] * 3 or orth != [0, 0, 0]: say("   a condition of the definition does not hold; no file written; stopped"); return 1
        back = []
        for ax, g in zip("ijk", gs):
            y = ONE; e = 0; hit = None
            for n in range(1, 65):
                y = omul(g, y); e += m
                if reduce(y, e) == (ONE, 0): hit = n; break
            back.append(f"{ax}: {hit if hit else 'none in 1..64'}")
        say(f"   1b number of multiplications after which the power of g is 1 again: " + "; ".join(back))
        C = cells_of(m, gs)
        unit = sum(dot(C[c][0], C[c][0]) == 4 ** C[c][1] for c in order)
        say(f"   2 cells with size squared exactly 1: {unit} of 512")
        if unit != 512: say("   a cell is not of size 1; no file written; stopped"); return 1
        emax = max(C[c][1] for c in order); bits = max(abs(v).bit_length() for c in order for v in C[c][0])
        say(f"   3 largest exponent of the denominator 2^e after reduction: {emax}; exponents (value: cells): {dict(sorted(Counter(C[c][1] for c in order).items()))}; largest number of bits of a numerator: {bits}")
        F = {c: frac(*C[c]) for c in order}; target = Fraction(a0, D); res4 = []; res5 = []
        for ax, nm in enumerate("ijk"):
            ok = 0; wrap = Counter()
            for c in order:
                nb = list(c); nb[ax] = (c[ax] + 1) % N; d = dot(F[c], F[tuple(nb)])
                if c[ax] < N - 1: ok += d == target
                else: wrap[d] += 1
            res4.append(f"{nm}: {ok} of {N * N * (N - 1)}"); res5.append(f"{nm}: " + ", ".join(f"{k}: {v}" for k, v in sorted(wrap.items())))
        say(f"   4 pairs of neighbours inside the range with inner product exactly {target}: " + "; ".join(res4))
        say(f"   5 inner products of the pairs across the end (index 7 and index 0), 64 for each direction (value: pairs): " + "; ".join(res5))
        vals = Counter(F[c] for c in order); up = len({max(v, tuple(-x for x in v)) for v in vals})
        say(f"   6 different values: {len(vals)} of 512; sizes of the groups of cells with the same value (size: groups): {dict(sorted(Counter(vals.values()).items()))}; different values when v and -v are counted as one: {up}")
        shifts = [(a, b, c) for a in range(N) for b in range(N) for c in range(N) if (a, b, c) != (0, 0, 0)
                  and all(F[((i + a) % N, (j + b) % N, (k + c) % N)] == F[(i, j, k)] for (i, j, k) in order)]
        say(f"   7 cyclic shifts (di, dj, dk) other than (0,0,0) that leave the whole state the same: {len(shifts)} {shifts[:8]}")
        pure = sum(F[c][0] == 0 for c in order); real = sum(all(v == 0 for v in F[c][1:]) for c in order); full = sum(all(v != 0 for v in F[c]) for c in order)
        say(f"   8 cells with real part 0: {pure}; cells that are real: {real}; cells with all 8 parts not zero: {full}")
        cells_text = ("i\tj\tk\texponent_e_of_the_denominator_2^e\t" + "\t".join(f"numerator_{x}" for x in range(8)) + "\tsize_squared\n" +
            "".join(f"{c[0]}\t{c[1]}\t{c[2]}\t{C[c][1]}\t" + "\t".join(str(v) for v in C[c][0]) + f"\t{dot(F[c], F[c])}\n" for c in order))
        head = ["# TRI_BIGEXP_STATE_V1", "# MANTISSA_FULL_LIMBS 1", f"N {N}", f"PREC_BITS {PREC}", "TAU 0", "E_DEC 0", f"NZ {len(order)}", "FORMAT BIGEXP_OCTONION_HEX"]
        lines = [" ".join([str(c[0]), str(c[1]), str(c[2])] + [token(v, C[c][1]) for v in C[c][0]]) for c in order]
        bad = 0
        for c, ln in zip(order, lines):
            t = ln.split(); back_val = tuple(read_token(t[3 + 2 * x], t[4 + 2 * x]) for x in range(8)); bad += back_val != F[c]
        say(f"   9 lines of the file read back as exact fractions and not equal to the placed value: {bad} of 512")
        if bad: say("   the written text does not give the placed values; no file written; stopped"); return 1
        out.append((name, cells_text, "\n".join(head + lines) + "\n"))
        summ.append("\t".join([name, f"2^{m}", str(a0), " | ".join(str(im) for im in ims), " | ".join(back), str(unit), str(emax), str(bits),
                               " | ".join(res4), " | ".join(res5), str(len(vals)), str(up), str(len(shifts)), str(pure), str(real), str(full)]))
    (HERE / "init").mkdir(); (HERE / "counts").mkdir()
    for name, cells_text, init_text in out:
        (HERE / "counts" / f"cells_{name}.tsv").write_text(cells_text); (HERE / "init" / f"{name}.tri2").write_text(init_text)
    (HERE / "counts" / "summary.tsv").write_text("name\tdenominator_of_g\treal_part_a_0\timaginary_parts_i_j_k\tmultiplications_until_1_again\tcells_of_size_1\tlargest_exponent_of_the_denominator\tlargest_bits_of_a_numerator\tneighbours_with_the_exact_inner_product\tinner_products_across_the_end\tdifferent_values\tdifferent_values_up_to_sign\tshifts_that_leave_the_state_the_same\tcells_with_real_part_0\tcells_that_are_real\tcells_with_all_8_parts_not_zero\n" + "\n".join(summ) + "\n")
    (HERE / "make_log.txt").write_text("\n".join(LOG) + "\n")
    files = sorted(p for p in HERE.rglob("*") if p.is_file() and p.name not in ("sha256.tsv", ".DS_Store") and "__pycache__" not in p.parts)
    (HERE / "sha256.tsv").write_text("".join(f"{hashlib.sha256(p.read_bytes()).hexdigest()}\t{p.relative_to(HERE)}\n" for p in files))
    return 0

if __name__ == "__main__":
    sys.exit(main())
