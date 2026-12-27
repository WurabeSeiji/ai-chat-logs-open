#!/usr/bin/env python3
"""八元数の積の表の検証（2x2x2、1 歩、4 つの初期値）: 初期値・項の一覧・積の表と性質・答えを作る。v1、2026-12-27

定義は同じフォルダの「定義_八元数の積の表の検証_2x2x2_1歩_4つの初期値_20261227.md」。この版はその 2〜5 節を行う。
走行系は動かさない。走行系のソース（cd_mul）も読み込まない。値は全部 Python の整数（丸め無し）。
出力（このフォルダの中だけ。すでにあれば上書きせずに止まる）:
  init/<名前>.tri2                    初期値 4 本（FORMAT BIGEXP_OCTONION_HEX）
  init/initial_values.tsv             初期値の全セル・全成分の整数
  terms/terms_<名前>.txt              結果の各セルに入る項（記号のまま）
  table/product_table.tsv             2 節の積の表 64 組
  table/properties.txt                表の性質を数えた結果
  answers/answer_<名前>.tsv           1 歩後の全セル・全成分の整数: 定義、別の順 A、別の順 B
  answers/summary.tsv                 初期値ごとの数（0 でない成分、A・B と違う成分、有効ビット数の最大）
  make_log.txt
使い方（このフォルダで）: python3 -B このファイル"""
import sys, time
from pathlib import Path
HERE = Path(__file__).resolve().parent
N = 2; PREC = 576
LOG = []
def say(*a):
    s = " ".join(str(x) for x in a); LOG.append(s); print(s, flush=True)

# ---- 2 節: 答えを作る側の積 ----
def qmul(a, b):  # ハミルトンの式 16 項
    a0, a1, a2, a3 = a; b0, b1, b2, b3 = b
    return (a0*b0 - a1*b1 - a2*b2 - a3*b3,
            a0*b1 + a1*b0 + a2*b3 - a3*b2,
            a0*b2 - a1*b3 + a2*b0 + a3*b1,
            a0*b3 + a1*b2 - a2*b1 + a3*b0)
def qconj(a): return (a[0], -a[1], -a[2], -a[3])
def qadd(a, b): return tuple(x + y for x, y in zip(a, b))
def qsub(a, b): return tuple(x - y for x, y in zip(a, b))
def omul(x, y):  # (a, b)(c, d) = (ac - conj(d) b, d a + b conj(c))
    a, b = tuple(x[:4]), tuple(x[4:]); c, d = tuple(y[:4]), tuple(y[4:])
    return qsub(qmul(a, c), qmul(qconj(d), b)) + qadd(qmul(d, a), qmul(b, qconj(c)))
def oadd(x, y): return tuple(p + q for p, q in zip(x, y))
ZERO = (0,) * 8
def unit(n): return tuple(1 if x == n else 0 for x in range(8))
def norm2(x): return sum(v * v for v in x)

# ---- 積の表と性質 ----
def make_table():
    T = {}
    for x in range(8):
        for y in range(8):
            p = omul(unit(x), unit(y)); nz = [(z, v) for z, v in enumerate(p) if v != 0]
            assert len(nz) == 1 and nz[0][1] in (1, -1), (x, y, p)
            T[(x, y)] = nz[0]
    return T

def properties(T):
    L = []
    L.append(f"e_0 is the unit (e_0 e_x = e_x and e_x e_0 = e_x), x = 0..7: {sum(T[(0, x)] == (x, 1) and T[(x, 0)] == (x, 1) for x in range(8))} of 8")
    L.append(f"e_x e_x = -e_0, x = 1..7: {sum(T[(x, x)] == (0, -1) for x in range(1, 8))} of 7")
    pairs = [(x, y) for x in range(1, 8) for y in range(1, 8) if x != y]
    L.append(f"e_x e_y = -e_y e_x, x and y in 1..7, x != y: {sum(T[(x, y)][0] == T[(y, x)][0] and T[(x, y)][1] == -T[(y, x)][1] for x, y in pairs)} of {len(pairs)}")
    L.append(f"for every x the 8 products e_x e_y go to 8 different places: {sum(len({T[(x, y)][0] for y in range(8)}) == 8 for x in range(8))} of 8; for every y likewise: {sum(len({T[(x, y)][0] for x in range(8)}) == 8 for y in range(8))} of 8")
    U = [unit(x) for x in range(8)] + [oadd(unit(x), unit(y)) for x in range(8) for y in range(x + 1, 8)]
    ok = sum(norm2(omul(u, v)) == norm2(u) * norm2(v) for u in U for v in U)
    L.append(f"|u v|^2 = |u|^2 |v|^2 for u and v in the 36 vectors e_x and e_x + e_x' (x < x'): {ok} of {len(U) ** 2}")
    same = minus = other = 0; lines = set()
    for x in range(1, 8):
        for y in range(1, 8):
            for z in range(1, 8):
                l = omul(omul(unit(x), unit(y)), unit(z)); r = omul(unit(x), omul(unit(y), unit(z)))
                if l == r: same += 1
                elif l == tuple(-v for v in r): minus += 1
                else: other += 1
            if x != y and T[(x, y)][1] == 1: lines.add(tuple(sorted((x, y, T[(x, y)][0]))))
    L.append(f"(e_x e_y) e_z against e_x (e_y e_z), x, y, z in 1..7 (343 triples): equal {same}; equal with the opposite sign {minus}; neither {other}")
    L.append(f"lines (sets x, y, z with e_x e_y = +e_z for some order): {len(lines)}: {sorted(lines)}")
    alt = sum(omul(omul(u, u), v) == omul(u, omul(u, v)) and omul(omul(v, u), u) == omul(v, omul(u, u)) for u in U for v in U)
    L.append(f"(u u) v = u (u v) and (v u) u = v (u u) for u and v in the same 36 vectors: {alt} of {len(U) ** 2}")
    return L

# ---- 3・4 節: 初期値 ----
A = tuple(4 ** x for x in range(8)); B = tuple(4 ** (8 * x) for x in range(8)); C = tuple(4 ** (7 - x) for x in range(8))
def cellno(i, j, k): return 4 * i + 2 * j + k
def init_1(): return {(0, 0, 1): ("a", A), (1, 0, 0): ("b", B), (0, 0, 0): ("1", unit(0))}
def init_2(): return {(0, 0, 1): ("a", A), (1, 1, 0): ("b", B), (0, 0, 0): ("c", C)}
def init_3(): return {(i, j, k): (f"e{cellno(i, j, k)}", unit(cellno(i, j, k))) for i in range(2) for j in range(2) for k in range(2)}
def init_4():
    d = {}
    for i in range(2):
        for j in range(2):
            for k in range(2):
                n = cellno(i, j, k)
                d[(i, j, k)] = (f"g{n}", tuple((-1) ** bin(n & x).count("1") * 2 ** (((2 * n + 1) * x + n) % 16) for x in range(8)))
    return d
INITS = [("init_1_cells_a_b_one", init_1), ("init_2_cells_a_b_c", init_2), ("init_3_cells_e0_to_e7", init_3), ("init_4_all_cells_all_parts", init_4)]
CELLS = [(i, j, k) for i in range(N) for j in range(N) for k in range(N)]

def token(v):  # 2 のべき乗 1 個（符号つき）を走行系の文字列に: 仮数 0.8（16 進）= 1/2、指数 n + 1
    assert v != 0 and abs(v) & (abs(v) - 1) == 0, v
    return ("-0.8@0" if v < 0 else "0.8@0") + f" {abs(v).bit_length()}"

def write_state(path, cells):
    nz = [c for c in CELLS if c in cells and any(cells[c][1])]
    out = ["# TRI_BIGEXP_STATE_V1", "# MANTISSA_FULL_LIMBS 1", f"N {N}", f"PREC_BITS {PREC}", "TAU 0", "E_DEC 0", f"NZ {len(nz)}", "FORMAT BIGEXP_OCTONION_HEX"]
    for c in nz:
        out.append(" ".join([str(c[0]), str(c[1]), str(c[2])] + [("0 0" if v == 0 else token(v)) for v in cells[c][1]]))
    path.write_text("\n".join(out) + "\n")

# ---- 5 節: Tri の定義どおりの 1 歩と、別の順 ----
def tri(cells, order):
    val = lambda c: cells[c][1] if c in cells else ZERO
    out = {}
    for (i, j, k) in CELLS:
        s = ZERO
        for p in range(N):
            for q in range(N):
                for r in range(N):
                    f1, f2, f3 = val((i, p, q)), val((q, j, r)), val((r, p, k))  # T_ipq, T_qjr, T_rpk
                    if order == "definition": t = omul(omul(f1, f2), f3)
                    elif order == "A": t = omul(omul(f1, f3), f2)
                    elif order == "B": t = omul(f1, omul(f2, f3))
                    s = oadd(s, t)
        out[(i, j, k)] = s
    return out

def terms(cells):
    out = {}
    for (i, j, k) in CELLS:
        L = []
        for p in range(N):
            for q in range(N):
                for r in range(N):
                    c1, c2, c3 = (i, p, q), (q, j, r), (r, p, k)
                    if c1 in cells and c2 in cells and c3 in cells:
                        L.append((f"({cells[c1][0]}*{cells[c2][0]})*{cells[c3][0]}", p, q, r))
        out[(i, j, k)] = L
    return out

def sig_bits(v):
    v = abs(v)
    return 0 if v == 0 else v.bit_length() - ((v & -v).bit_length() - 1)

def main():
    for d in ("init", "terms", "table", "answers"):
        if (HERE / d).exists(): print(f"the folder {d} exists already; nothing is overwritten; stopped"); return 1
    say(f"made {time.strftime('%Y-%m-%d %H:%M:%S')} by {Path(__file__).name}")
    T = make_table(); (HERE / "table").mkdir()
    (HERE / "table" / "product_table.tsv").write_text("left_x\tright_y\tplace_z\tsign\n" + "".join(f"{x}\t{y}\t{T[(x, y)][0]}\t{T[(x, y)][1]:+d}\n" for x in range(8) for y in range(8)))
    P = properties(T); (HERE / "table" / "properties.txt").write_text("\n".join(P) + "\n")
    say("== product table of section 2: properties =="); [say("  ", l) for l in P]
    for d in ("init", "terms", "answers"): (HERE / d).mkdir()
    iv = ["name\ti\tj\tk\tsymbol\t" + "\t".join(f"part_{x}" for x in range(8))]; summ = []
    stop = False
    for name, f in INITS:
        cells = f(); say(f"== {name} ==")
        for c in CELLS:
            if c in cells: iv.append("\t".join([name, str(c[0]), str(c[1]), str(c[2]), cells[c][0]] + [str(v) for v in cells[c][1]]))
        tm = terms(cells)
        (HERE / "terms" / f"terms_{name}.txt").write_text("".join(f"cell ({c[0]},{c[1]},{c[2]}): {len(tm[c])} terms: " + " + ".join(t[0] for t in tm[c]) + "\n" for c in CELLS))
        for c in CELLS: say(f"   cell {c}: {len(tm[c])} terms" + (": " + " + ".join(t[0] for t in tm[c]) if len(tm[c]) <= 4 else ""))
        if name == "init_1_cells_a_b_one":
            e1 = [t[0] for t in tm[(1, 0, 1)]] == ["(b*1)*a"]; e2 = sorted(t[0] for t in tm[(0, 0, 0)]) == sorted(["(a*b)*1", "(1*a)*b", "(1*1)*1"])
            say(f"   expected by hand (section 4): cell (1,0,1) is (b*1)*a only: {e1}; cell (0,0,0) is (a*b)*1 + (1*a)*b + (1*1)*1: {e2}"); stop |= not (e1 and e2)
        if name == "init_2_cells_a_b_c":
            e1 = [t[0] for t in tm[(0, 1, 0)]] == ["(a*b)*c"]
            say(f"   expected by hand (section 4): cell (0,1,0) is (a*b)*c only: {e1}"); stop |= not e1
        D, RA, RB = tri(cells, "definition"), tri(cells, "A"), tri(cells, "B")
        rows = ["i\tj\tk\tpart\tby_the_definition\tother_order_A_first_times_third_then_times_second\tother_order_B_first_times_the_product_of_second_and_third"]
        nzc = dA = dB = 0; mb = 0
        for c in CELLS:
            for z in range(8):
                rows.append(f"{c[0]}\t{c[1]}\t{c[2]}\t{z}\t{D[c][z]}\t{RA[c][z]}\t{RB[c][z]}")
                nzc += D[c][z] != 0; dA += D[c][z] != RA[c][z]; dB += D[c][z] != RB[c][z]; mb = max(mb, sig_bits(D[c][z]), sig_bits(RA[c][z]), sig_bits(RB[c][z]))
        (HERE / "answers" / f"answer_{name}.tsv").write_text("\n".join(rows) + "\n")
        say(f"   answer by the definition: parts not zero {nzc} of 64; parts where order A differs {dA}; parts where order B differs {dB}; largest number of significant bits of a part (definition, A, B) {mb} (limit {PREC})")
        summ.append(f"{name}\t{len(cells)}\t{nzc}\t{dA}\t{dB}\t{mb}")
        if mb > PREC: say("   more significant bits than --prec; stopped"); stop = True
        if not stop: write_state(HERE / "init" / f"{name}.tri2", cells)
    (HERE / "init" / "initial_values.tsv").write_text("\n".join(iv) + "\n")
    (HERE / "answers" / "summary.tsv").write_text("name\tcells_not_zero_in_the_initial_value\tparts_not_zero_in_the_answer\tparts_where_order_A_differs\tparts_where_order_B_differs\tlargest_significant_bits\n" + "\n".join(summ) + "\n")
    say("STOPPED: an expectation of the definition document does not hold; the initial value files are not complete" if stop else "all 4 initial value files written")
    (HERE / "make_log.txt").write_text("\n".join(LOG) + "\n")
    return 1 if stop else 0

if __name__ == "__main__":
    sys.exit(main())
