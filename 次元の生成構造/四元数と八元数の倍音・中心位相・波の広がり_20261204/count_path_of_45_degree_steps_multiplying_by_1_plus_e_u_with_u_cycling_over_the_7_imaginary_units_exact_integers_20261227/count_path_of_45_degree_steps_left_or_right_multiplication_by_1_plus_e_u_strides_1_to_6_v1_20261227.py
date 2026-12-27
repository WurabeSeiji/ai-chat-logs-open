#!/usr/bin/env python3
"""45 度ずつ進む道筋（1 + e_u を掛ける、向き u は 7 個を順に回す）の数え上げ。v1、2026-12-27

定義は同じフォルダの「定義_45度ずつ進む道筋_1足すe_uを掛ける_向きは7個を順に回す_数え上げ_20261227.md」。
Tri の演算はしない。値は全部 Python の整数（丸め無し）。出力は results/ と sha256.tsv（すでにあれば上書きせずに止まる）。
使い方（このフォルダで）: python3 -B このファイル"""
import hashlib, sys, time
from math import gcd
from pathlib import Path
HERE = Path(__file__).resolve().parent; RES = HERE / "results"
LIMIT = 7 * 100000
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
def unit(n): return tuple(1 if x == n else 0 for x in range(8))
ONE = unit(0)
def step_factor(u): return tuple(1 if x in (0, u) else 0 for x in range(8))  # 1 + e_u
def reduce(x):
    g = 0
    for v in x: g = gcd(g, abs(v))
    return g, tuple(v // g for v in x)
def dot(x, y): return sum(p * q for p, q in zip(x, y))

def one_case(side, s):
    name = f"{side}_multiplication_stride_{s}"
    y = ONE; n = 0; rows = []; first_one = None; period = None; ok45 = 0
    while n < LIMIT:
        n += 1; u = ((n - 1) * s) % 7 + 1
        x = omul(step_factor(u), y) if side == "left" else omul(y, step_factor(u))   # y は前の歩の値を最大公約数で割ったもの（角と次の y は変わらない）
        d = dot(x, y); is45 = d > 0 and 2 * d * d == dot(x, x) * dot(y, y); ok45 += is45
        g, y = reduce(x)
        rows.append((n, u, g, y, dot(y, y), is45))
        if y == ONE and first_one is None: first_one = n
        if y == ONE and n % 7 == 0: period = n; break
    T = rows  # 1 周期ぶん（戻らなければ上限まで）
    kinds = len({r[3] for r in T}); kinds7 = len({(r[3], r[0] % 7) for r in T})
    real = [r[0] for r in T if all(v == 0 for v in r[3][1:])]; pure = [r[0] for r in T if r[3][0] == 0]
    norms = sorted({r[4] for r in T}); absv = sorted({abs(v) for r in T for v in r[3]}); gs = sorted({r[2] for r in T})
    y7 = T[6][3] if len(T) >= 7 else None
    with open(RES / f"path_{name}.tsv", "w") as f:
        f.write("n\tu\tdivided_by_g\t" + "\t".join(f"y_part_{k}" for k in range(8)) + "\tsum_of_squares_of_y\tangle_to_the_previous_is_exactly_45_degrees\n")
        f.write("0\t-\t1\t" + "\t".join(str(v) for v in ONE) + "\t1\t-\n")
        for r in T: f.write(f"{r[0]}\t{r[1]}\t{r[2]}\t" + "\t".join(str(v) for v in r[3]) + f"\t{r[4]}\t{r[5]}\n")
    say(f"== {name} ==")
    say(f"   steps counted {len(T)}; steps with exactly 45 degrees to the previous value {ok45} of {len(T)}")
    say(f"   first n with y_n = y_0: {first_one}; period (first n with y_n = y_0 and n a multiple of 7): {period if period else 'not returned within ' + str(LIMIT)}")
    say(f"   in one period: kinds of y {kinds}; kinds of (y, n mod 7) {kinds7}")
    say(f"   n with y real (+1 or -1): {[(k, T[k - 1][3][0]) for k in real]}")
    say(f"   number of n with real part 0: {len(pure)}; first ones {pure[:12]}")
    say(f"   sums of squares of y: {norms}; absolute values of the parts of y: {absv}; divisors g: {gs}")
    say(f"   y after 7 steps: {y7}; its sum of squares {dot(y7, y7) if y7 else '-'}; number of 7-step blocks in one period {period // 7 if period else '-'}")
    return [name, str(len(T)), f"{ok45} of {len(T)}", str(first_one), str(period) if period else "not returned", str(period // 7) if period else "-", str(kinds), str(kinds7),
            str(len(real)), str(len(pure)), " ".join(map(str, norms)), " ".join(map(str, absv)), " ".join(map(str, y7)) if y7 else "-"]

def main():
    if RES.exists(): print("the folder results exists already; nothing is overwritten; stopped"); return 1
    RES.mkdir(); say(f"made {time.strftime('%Y-%m-%d %H:%M:%S')} by {Path(__file__).name}; limit {LIMIT} steps")
    rows = [one_case(side, s) for side in ("left", "right") for s in range(1, 7)]
    cols = ["case", "steps_counted", "steps_with_exactly_45_degrees", "first_n_with_y_equal_to_y_0", "period", "number_of_7_step_blocks_in_one_period", "kinds_of_y_in_one_period",
            "kinds_of_y_and_n_mod_7", "number_of_n_with_y_real", "number_of_n_with_real_part_0", "sums_of_squares_of_y", "absolute_values_of_the_parts_of_y", "y_after_7_steps"]
    (RES / "summary_12_cases.tsv").write_text("\t".join(cols) + "\n" + "".join("\t".join(r) + "\n" for r in rows))
    (RES / "log.txt").write_text("\n".join(LOG) + "\n")
    files = sorted(p for p in HERE.rglob("*") if p.is_file() and p.name not in ("sha256.tsv", ".DS_Store") and "__pycache__" not in p.parts)
    (HERE / "sha256.tsv").write_text("".join(f"{hashlib.sha256(p.read_bytes()).hexdigest()}\t{p.relative_to(HERE)}\n" for p in files))
    return 0

if __name__ == "__main__":
    sys.exit(main())
