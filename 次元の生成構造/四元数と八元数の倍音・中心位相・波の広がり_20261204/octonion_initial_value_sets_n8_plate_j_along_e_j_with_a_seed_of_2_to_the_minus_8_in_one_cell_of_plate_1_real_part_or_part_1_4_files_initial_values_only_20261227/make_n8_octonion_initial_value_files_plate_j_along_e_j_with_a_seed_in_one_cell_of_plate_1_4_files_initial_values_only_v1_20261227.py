#!/usr/bin/env python3
"""八元数のセルの初期値（N = 8）：板 j を e_j の向きに置いた 2 組に、種を 1 セルだけ入れた 4 本を作り、確かめる。v1、2026-12-27

定義は同じフォルダの「定義_八元数の初期値_N8_板jをe_jの向きに置いた2組に種を1セルだけ入れる_板1のセルに実数部の種とe_1向きの種_大きさ2の-8乗_4本_初期値のみ_20261227.md」。
元の 2 組の初期値ファイルを読み、1 セルの 1 成分に 2 のべき乗を足して書く。ファイルの書き方と読み戻しは元の初期値のプログラム v1 と同じ。
初期値を作るだけ。Tri の演算はしない。走行系は動かさない。値は厳密な分数で持つ（丸め無し。割り算は 2 のべき乗の分母だけ）。
出力は init/、counts/、make_log.txt、sha256.tsv（すでにあれば上書きせずに止まる）。
使い方（このフォルダで）: python3 -B このファイル"""
import hashlib, sys, time
from fractions import Fraction
from pathlib import Path
HERE = Path(__file__).resolve().parent
BASE = HERE.parent / "octonion_initial_value_sets_n8_plate_j_along_e_j_with_commuting_real_tables_4_plates_square_plus_and_4_plates_square_minus_2_sets_initial_values_only_20261227"
BASES = [("set_1", "set_1_x_is_0_-1_1_0_cells_are_0_or_plus_minus_e_j"), ("set_2", "set_2_x_is_1_1_-2_-1_cells_are_0_or_plus_minus_1_2_4_8_times_e_j")]
SEED_CELL = (0, 1, 1); SEED_EXPONENT = 8  # 種 = +2^-8
SEEDS = [("real_part", 0), ("part_1", 1)]  # 名前、種を足す成分
N = 8; PREC = 576
LOG = []
def say(*a):
    s = " ".join(str(x) for x in a); LOG.append(s); print(s, flush=True)

def token(v, e):  # 走行系の書き方: 仮数 0.<16 進>@0（最上位の桁が 8..f、末尾の 0 は除く）と指数（分子のビット数 - 分母の指数）
    if v == 0: return "0 0"
    a = abs(v); L = a.bit_length(); d = format(a << ((4 - L % 4) % 4), "x").rstrip("0")
    return ("-0." if v < 0 else "0.") + d + f"@0 {L - e}"
def read_token(mt, et):  # 走行系の読み方（set_from_hex_tokens）と同じ規則で厳密な分数に戻す
    if mt == "0": return Fraction(0)
    neg = mt.startswith("-"); body = mt.lstrip("-"); mant, ex16 = body.split("@"); ip, fp = mant.split(".")
    val = Fraction(int(ip + fp, 16)) * Fraction(16) ** (int(ex16) - len(fp)) * Fraction(2) ** int(et)
    return -val if neg else val
def read_file(text):  # {(i, j, k): 8 個の分数}（ファイルにある行だけ）
    cells = {}; body = False
    for ln in text.splitlines():
        if not ln or ln[0] == "#": continue
        t = ln.split()
        if not body:
            if t[0] == "FORMAT":
                if t[1] != "BIGEXP_OCTONION_HEX": raise RuntimeError("format " + t[1])
                body = True
            continue
        cells[(int(t[0]), int(t[1]), int(t[2]))] = tuple(read_token(t[3 + 2 * x], t[4 + 2 * x]) for x in range(8))
    return cells
def num_exp(q):  # 分数 q（分母は 2 のべき乗）-> (整数の分子, 分母の指数)
    d = q.denominator
    if d & (d - 1): raise RuntimeError(f"denominator {d} is not a power of 2")
    return q.numerator, d.bit_length() - 1
def odd_part_bits(q):
    a = abs(q.numerator)
    while a and a % 2 == 0: a //= 2
    return a.bit_length()

def main():
    for d in ("init", "counts"):
        if (HERE / d).exists(): print(f"the folder {d} exists already; nothing is overwritten; stopped"); return 1
    say(f"made {time.strftime('%Y-%m-%d %H:%M:%S')} by {Path(__file__).name}")
    listed = {l.split("\t")[1]: l.split("\t")[0] for l in (BASE / "sha256.tsv").read_text().splitlines() if l.strip()}
    seed = Fraction(1, 2 ** SEED_EXPONENT); order = [(i, j, k) for i in range(N) for j in range(N) for k in range(N)]; zero = (Fraction(0),) * 8
    out = []; summ = []
    for short, name in BASES:
        rel = f"init/{name}.tri2"; raw = (BASE / rel).read_bytes(); h = hashlib.sha256(raw).hexdigest()
        say(f"== base {name} ==")
        say(f"   1 SHA-256 of the base file {h}; equal to the line of sha256.tsv of the base folder: {listed.get(rel) == h}")
        if listed.get(rel) != h: say("   the base file is not the listed one; no file written; stopped"); return 1
        base = read_file(raw.decode())
        if any(all(x == 0 for x in v) for v in base.values()): say("   the base file has a line with all parts zero; stopped"); return 1
        v0 = base.get(SEED_CELL)
        say(f"   2 value of the cell {SEED_CELL} in the base: {None if v0 is None else [str(x) for x in v0]}")
        if v0 is None: say("   the cell of the seed is zero in the base; no file written; stopped"); return 1
        for sname, comp in SEEDS:
            fname = f"{short}_seed_{sname}_plus_2_to_the_minus_{SEED_EXPONENT}_in_cell_{SEED_CELL[0]}_{SEED_CELL[1]}_{SEED_CELL[2]}"
            say(f"   -- {fname}: + 2^-{SEED_EXPONENT} to part {comp} of the cell {SEED_CELL} --")
            new = dict(base); new[SEED_CELL] = tuple(x + seed if m == comp else x for m, x in enumerate(v0))
            diffs = [(c, m, new.get(c, zero)[m] - base.get(c, zero)[m]) for c in order for m in range(8) if new.get(c, zero)[m] != base.get(c, zero)[m]]
            ok3 = diffs == [(SEED_CELL, comp, seed)]
            say(f"      3 parts that differ from the base: {len(diffs)}; the only difference is + 2^-{SEED_EXPONENT} at part {comp} of the cell {SEED_CELL}: {ok3}")
            nz = [c for c in order if c in new and any(new[c])]; nz0 = [c for c in order if c in base]
            say(f"      4 cells not zero: {len(nz)} (base: {len(nz0)}); the same set of cells: {nz == nz0}")
            say(f"      5 value of the cell {SEED_CELL}: {[str(x) for x in new[SEED_CELL]]}; bits the mantissa of part {comp} needs: {odd_part_bits(new[SEED_CELL][comp])}")
            if not ok3 or nz != nz0: say("      a condition of the definition does not hold; no file written; stopped"); return 1
            head = ["# TRI_BIGEXP_STATE_V1", "# MANTISSA_FULL_LIMBS 1", f"N {N}", f"PREC_BITS {PREC}", "TAU 0", "E_DEC 0", f"NZ {len(nz)}", "FORMAT BIGEXP_OCTONION_HEX"]
            lines = [" ".join([str(c[0]), str(c[1]), str(c[2])] + [token(*num_exp(x)) for x in new[c]]) for c in nz]
            text = "\n".join(head + lines) + "\n"; back = read_file(text); bad = sum(back.get(c) != new[c] for c in nz) + (len(back) != len(nz))
            say(f"      6 lines of the file read back as exact fractions and not equal to the placed value: {bad} of {len(nz)}")
            if bad: say("      the written text does not give the placed values; no file written; stopped"); return 1
            same_lines = sum(a == b for a, b in zip(text.splitlines(), raw.decode().splitlines()))
            say(f"      lines of the text equal to the same line of the base file: {same_lines} of {len(text.splitlines())}")
            out.append((fname, text))
            summ.append("\t".join([fname, name, str(SEED_CELL), str(comp), f"2^-{SEED_EXPONENT}", " ".join(str(x) for x in v0), " ".join(str(x) for x in new[SEED_CELL]), str(len(nz)), str(odd_part_bits(new[SEED_CELL][comp]))]))
    (HERE / "init").mkdir(); (HERE / "counts").mkdir()
    for fname, text in out: (HERE / "init" / f"{fname}.tri2").write_text(text)
    (HERE / "counts" / "summary.tsv").write_text("name\tbase\tcell_of_the_seed\tpart_of_the_seed\tseed\tvalue_of_the_cell_in_the_base\tvalue_of_the_cell_with_the_seed\tcells_not_zero\tbits_of_the_mantissa_of_the_part_with_the_seed\n" + "\n".join(summ) + "\n")
    (HERE / "make_log.txt").write_text("\n".join(LOG) + "\n")
    files = sorted(p for p in HERE.rglob("*") if p.is_file() and p.name not in ("sha256.tsv", ".DS_Store") and "__pycache__" not in p.parts)
    (HERE / "sha256.tsv").write_text("".join(f"{hashlib.sha256(p.read_bytes()).hexdigest()}\t{p.relative_to(HERE)}\n" for p in files))
    return 0

if __name__ == "__main__":
    sys.exit(main())
