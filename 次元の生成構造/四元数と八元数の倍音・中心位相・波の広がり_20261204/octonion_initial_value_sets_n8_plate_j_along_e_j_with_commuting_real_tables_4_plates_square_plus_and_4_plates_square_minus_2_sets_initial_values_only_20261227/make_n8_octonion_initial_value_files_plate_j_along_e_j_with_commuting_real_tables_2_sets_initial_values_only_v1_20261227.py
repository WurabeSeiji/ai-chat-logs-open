#!/usr/bin/env python3
"""八元数のセルの初期値（N = 8、板 j を e_j の向きに置き、板の中身を互いに交換する実数の表にする置き方、2 組）を作り、数える。v1、2026-12-27

定義は同じフォルダの「定義_八元数の初期値_N8_板jをe_jの向きに置き実数の表は互いに交換する_足し合わせが1個にまとまる置き方_2組_初期値のみ_20261227.md」。
同じ日の「大きさ 1 のまま回す置き方」の初期値のプログラム v1 を元にした（八元数の積、ファイルの書き方と読み戻しは同じ）。
初期値を作るだけ。Tri の演算はしない。走行系は動かさない。値は整数だけで持つ（丸め無し、割り算無し）。
出力は init/、counts/、make_log.txt、sha256.tsv（すでにあれば上書きせずに止まる）。
使い方（このフォルダで）: python3 -B このファイル"""
import hashlib, sys, time
from collections import Counter
from fractions import Fraction
from pathlib import Path
HERE = Path(__file__).resolve().parent
N = 8; PREC = 576
# 名前、2 x 2 の表 X（X^2 = -1 となるもの）
SETS = [
    ("set_1_x_is_0_-1_1_0_cells_are_0_or_plus_minus_e_j", ((0, -1), (1, 0))),
    ("set_2_x_is_1_1_-2_-1_cells_are_0_or_plus_minus_1_2_4_8_times_e_j", ((1, 1), (-2, -1))),
]
I2 = ((1, 0), (0, 1))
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
def unit(m): return tuple(1 if x == m else 0 for x in range(8))
def bit(n, t): return (n >> t) & 1
def popcount(n): return bin(n).count("1")

def mmul(A, B): return tuple(tuple(sum(A[i][q] * B[q][k] for q in range(len(B))) for k in range(len(B[0]))) for i in range(len(A)))
def scalar(c, n): return tuple(tuple(c if i == k else 0 for k in range(n)) for i in range(n))
def table(j, X):  # (R_j)_ik = 積 t = 0, 1, 2 の (j の t 桁目が 1 なら X、0 なら単位行列)[i の t 桁目][k の t 桁目]
    return tuple(tuple((X if bit(j, 0) else I2)[bit(i, 0)][bit(k, 0)] * (X if bit(j, 1) else I2)[bit(i, 1)][bit(k, 1)] * (X if bit(j, 2) else I2)[bit(i, 2)][bit(k, 2)]
                       for k in range(N)) for i in range(N))

def token(v, e):  # 走行系の書き方: 仮数 0.<16 進>@0（最上位の桁が 8..f、末尾の 0 は除く）と指数（分子のビット数 - 分母の指数）
    if v == 0: return "0 0"
    a = abs(v); L = a.bit_length(); d = format(a << ((4 - L % 4) % 4), "x").rstrip("0")
    return ("-0." if v < 0 else "0.") + d + f"@0 {L - e}"
def read_token(mt, et):  # 走行系の読み方（set_from_hex_tokens）と同じ規則で厳密な分数に戻す
    if mt == "0": return Fraction(0)
    neg = mt.startswith("-"); body = mt.lstrip("-"); mant, ex16 = body.split("@"); ip, fp = mant.split(".")
    val = Fraction(int(ip + fp, 16)) * Fraction(16) ** (int(ex16) - len(fp)) * Fraction(2) ** int(et)
    return -val if neg else val
def odd_part_bits(v):  # 2 のべき乗で割り切れる分を除いた残りのビット数（仮数部に要るビット数）
    a = abs(v)
    while a % 2 == 0: a //= 2
    return a.bit_length()

def main():
    for d in ("init", "counts"):
        if (HERE / d).exists(): print(f"the folder {d} exists already; nothing is overwritten; stopped"); return 1
    say(f"made {time.strftime('%Y-%m-%d %H:%M:%S')} by {Path(__file__).name}")
    # 1 (e_p e_j) e_p = sigma(p, j) e_j
    say("== 1 (e_p e_j) e_p for the 64 pairs (p, j) by the octonion product ==")
    sigma = {}; not_pm = 0; rule_bad = 0; flex_bad = 0
    for p in range(8):
        for j in range(8):
            y = omul(omul(unit(p), unit(j)), unit(p)); y2 = omul(unit(p), omul(unit(j), unit(p)))
            if y == unit(j): s = 1
            elif y == tuple(-v for v in unit(j)): s = -1
            else: s = 0; not_pm += 1
            sigma[(p, j)] = s; flex_bad += y != y2
            rule = 1 if p == 0 else (-1 if j == 0 else (-1 if p == j else 1))
            rule_bad += s != rule
    say(f"   pairs for which the result is not plus or minus e_j: {not_pm} of 64; pairs whose sign differs from the rule of the definition: {rule_bad} of 64; pairs for which e_p (e_j e_p) differs: {flex_bad} of 64")
    for p in range(8): say(f"   p = {p}: sigma(p, j) for j = 0..7: " + " ".join(f"{sigma[(p, j)]:+d}" for j in range(8)))
    if not_pm or rule_bad: say("   the rule of the definition does not hold; no file written; stopped"); return 1
    sigma_text = "p\\j\t" + "\t".join(str(j) for j in range(8)) + "\n" + "".join(f"{p}\t" + "\t".join(str(sigma[(p, j)]) for j in range(8)) + "\n" for p in range(8))
    order = [(i, j, k) for i in range(N) for j in range(N) for k in range(N)]
    out = []; summ = []
    for name, X in SETS:
        say(f"== {name}: X = {X} ==")
        x2 = mmul(X, X); say(f"   2 X^2 = {x2} (must be minus the unit table)")
        if x2 != scalar(-1, 2): say("   X^2 is not minus the unit table; no file written; stopped"); return 1
        R = [table(j, X) for j in range(N)]
        nc = sum(mmul(R[p], R[q]) != mmul(R[q], R[p]) for p in range(N) for q in range(p + 1, N))
        say(f"   3 pairs of tables that do not commute: {nc} of 28")
        s = []; sq_bad = 0
        for j in range(N):
            sq = mmul(R[j], R[j]); sj = 1 if sq == scalar(1, N) else (-1 if sq == scalar(-1, N) else 0)
            s.append(sj); sq_bad += sj == 0 or sj != (-1) ** popcount(j)
        say(f"   4 s_j (R_j^2 = s_j times the unit table) for j = 0..7: " + " ".join(f"{v:+d}" for v in s) + f"; tables whose square is not (-1)^(number of ones of j) times the unit table: {sq_bad} of 8")
        if nc or sq_bad: say("   a condition of the definition does not hold; no file written; stopped"); return 1
        S = [sum(sigma[(p, j)] * s[p] for p in range(N)) for j in range(N)]
        pow2 = [abs(v) != 0 and abs(v) & (abs(v) - 1) == 0 for v in S]
        say(f"   5 S_j = sum over p of sigma(p, j) s_p for j = 0..7: " + " ".join(f"{v:+d}" for v in S) + f"; S_j whose absolute value is a power of 2: {sum(pow2)} of 8")
        if not all(pow2): say("   an S_j is not plus or minus a power of 2; no file written; stopped"); return 1
        say(f"      plates that keep their sign at every step by the formula (S_j > 0): {[j for j in range(N) if S[j] > 0]}; plates that change sign at every step (S_j < 0): {[j for j in range(N) if S[j] < 0]}")
        C = {(i, j, k): tuple(R[j][i][k] if m == j else 0 for m in range(8)) for (i, j, k) in order}
        nzc = [c for c in order if any(C[c])]
        per_plate = [sum(1 for c in nzc if c[1] == j) for j in range(N)]
        say(f"   6a cells not zero: {len(nzc)} of 512; by plate j = 0..7: {per_plate}; by index i = 0..7: {[sum(1 for c in nzc if c[0] == i) for i in range(N)]}; by index k = 0..7: {[sum(1 for c in nzc if c[2] == k) for k in range(N)]}")
        sizes = Counter(abs(C[c][c[1]]) for c in nzc); bits = max(odd_part_bits(v) for c in nzc for v in C[c] if v)
        say(f"   6b sizes of the cells not zero (size: cells): {dict(sorted(sizes.items()))}; largest number of bits a mantissa needs: {bits}")
        if bits != 1: say("   a cell needs more than 1 bit; no file written; stopped"); return 1
        wrong_dir = sum(1 for c in nzc if any(v != 0 for m, v in enumerate(C[c]) if m != c[1]))
        say(f"   6c cells not zero with a part other than part j not zero: {wrong_dir}")
        vals = Counter(C[c] for c in nzc); up = len({max(v, tuple(-x for x in v)) for v in vals})
        say(f"   6d different values among the cells not zero: {len(vals)}; different values when v and -v are counted as one: {up}")
        shifts = [(a, b, c) for a in range(N) for b in range(N) for c in range(N) if (a, b, c) != (0, 0, 0)
                  and all(C[((i + a) % N, (j + b) % N, (k + c) % N)] == C[(i, j, k)] for (i, j, k) in order)]
        say(f"   6e cyclic shifts (di, dj, dk) other than (0,0,0) that leave the whole state the same: {len(shifts)} {shifts[:8]}")
        head = ["# TRI_BIGEXP_STATE_V1", "# MANTISSA_FULL_LIMBS 1", f"N {N}", f"PREC_BITS {PREC}", "TAU 0", "E_DEC 0", f"NZ {len(nzc)}", "FORMAT BIGEXP_OCTONION_HEX"]
        lines = [" ".join([str(c[0]), str(c[1]), str(c[2])] + [token(v, 0) for v in C[c]]) for c in nzc]
        bad = 0
        for c, ln in zip(nzc, lines):
            t = ln.split(); back_val = tuple(read_token(t[3 + 2 * x], t[4 + 2 * x]) for x in range(8)); bad += back_val != tuple(Fraction(v) for v in C[c])
        say(f"   7 lines of the file read back as exact fractions and not equal to the placed value: {bad} of {len(nzc)}")
        if bad: say("   the written text does not give the placed values; no file written; stopped"); return 1
        tables_text = "".join(f"R_{j} (plate j = {j}, direction e_{j}, s_j = {s[j]:+d}, S_j = {S[j]:+d}); rows i = 0..7, columns k = 0..7\n" + "".join("\t".join(str(v) for v in row) + "\n" for row in R[j]) + "\n" for j in range(N))
        cells_text = "i\tj\tk\t" + "\t".join(f"part_{x}" for x in range(8)) + "\n" + "".join(f"{c[0]}\t{c[1]}\t{c[2]}\t" + "\t".join(str(v) for v in C[c]) + "\n" for c in order)
        sj_text = "j\tnumber_of_ones_of_j\ts_j\tS_j\tcells_not_zero_in_the_plate\n" + "".join(f"{j}\t{popcount(j)}\t{s[j]}\t{S[j]}\t{per_plate[j]}\n" for j in range(N))
        out.append((name, tables_text, cells_text, sj_text, "\n".join(head + lines) + "\n"))
        summ.append("\t".join([name, str(X), " ".join(f"{v:+d}" for v in s), " ".join(f"{v:+d}" for v in S), str(len(nzc)), " ".join(str(v) for v in per_plate),
                               str(dict(sorted(sizes.items()))), str(bits), str(len(vals)), str(up), str(len(shifts))]))
    (HERE / "init").mkdir(); (HERE / "counts").mkdir()
    (HERE / "counts" / "sigma_of_p_and_j.tsv").write_text(sigma_text)
    for name, tables_text, cells_text, sj_text, init_text in out:
        (HERE / "counts" / f"tables_{name}.txt").write_text(tables_text); (HERE / "counts" / f"cells_{name}.tsv").write_text(cells_text)
        (HERE / "counts" / f"s_j_and_S_j_{name}.tsv").write_text(sj_text); (HERE / "init" / f"{name}.tri2").write_text(init_text)
    (HERE / "counts" / "summary.tsv").write_text("name\tX\ts_j_for_j_0_to_7\tS_j_for_j_0_to_7\tcells_not_zero\tcells_not_zero_by_plate\tsizes_of_the_cells\tlargest_bits_of_a_mantissa\tdifferent_values\tdifferent_values_up_to_sign\tshifts_that_leave_the_state_the_same\n" + "\n".join(summ) + "\n")
    (HERE / "make_log.txt").write_text("\n".join(LOG) + "\n")
    files = sorted(p for p in HERE.rglob("*") if p.is_file() and p.name not in ("sha256.tsv", ".DS_Store") and "__pycache__" not in p.parts)
    (HERE / "sha256.tsv").write_text("".join(f"{hashlib.sha256(p.read_bytes()).hexdigest()}\t{p.relative_to(HERE)}\n" for p in files))
    return 0

if __name__ == "__main__":
    sys.exit(main())
