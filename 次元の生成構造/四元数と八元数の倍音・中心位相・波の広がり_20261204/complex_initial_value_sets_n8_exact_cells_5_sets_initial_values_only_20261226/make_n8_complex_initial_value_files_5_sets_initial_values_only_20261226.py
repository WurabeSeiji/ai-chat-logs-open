#!/usr/bin/env python3
"""N = 8 の複素数の初期値ファイルを 5 組作る。作るのは初期値だけで、Tri は一度も計算しない（歩を進めない）。2026-12-26
値の計算に使うのは整数だけ（cos・sin・平方根・乱数・浮動小数は使わない）。

マス:   全部 i^a (1+i)^n（a = 0..3、n は整数）。8 通りの位相 × 2 の累乗（√2 を含む）で、実部・虚部はそれぞれ 0 か ±2^m。
作り方: 2×2×2 の状態 L を 3 段掛ける。T[i,j,k] = L[i2,j2,k2] L[i1,j1,k1] L[i0,j0,k0]（i = 4 i2 + 2 i1 + i0、j, k も同じ）。
L の出どころ:
   組 1  配列 1（packed_lib の A1 の行を読む。実数の対照）
   組 2〜5  今日の 2×2×2 の数え上げの結果の表（states_kept_...tsv）から、下の条件に合う行を選ぶ。
            条件に合う行が複数あるときは番号が最小の行にする（これは決め方をそろえるためだけの規則で、その行が特別という意味は無い）。
   組 2  段 A・最後の歩に 0 のマスなし・形の周期 1・周期に入るまで 0 歩・基準のマスの位相が動かない
   組 3  段 A・最後の歩に 0 のマスなし・形の周期 2・周期に入るまで 0 歩・基準のマスの位相の周期 8
   組 4  段 B・最後の歩に 0 のマスなし・周期に入るまで 0 歩・大きさの違うマスを含む（固定後の形に n ≠ 0 のマスがある）
   組 5  段 A・最後の歩に 0 のマスがある
   ここでの「周期」などは数え上げの表に書いてある 2×2×2 の状態の性質で、このプログラムでは計算も確認もしない。
   8×8×8 にしたあとの性質についても、このプログラムは何も計算しない。
ファイル: 走行系 bitexact_v1_1 のソース（load_state_v0_8・set_from_hex_tokens・save_state_v0_8・mant_to_hex_token_full）を読んで合わせた形式。
          値 = 仮数 × 2^e。±2^m は仮数 ±0.8@0（16 進の 0.8 = 1/2）、e = m + 1。0 の部分は "0 0"。マスは (i, j, k) の昇順。
          虚部が全部 0 の組は FORMAT BIGEXP_HEX（実部だけ）、それ以外は BIGEXP_COMPLEX_HEX。
          PREC_BITS の行は走行系が読み飛ばす行。照合 1・2 で使った 576 を書く。走行系で読めることは、このプログラムでは確かめていない。
確かめ（Tri は使わない）:
   a. 表の番号から読んだ 8 マスが、表の「0 歩目の形」の列と合うこと
   b. 3 段の積を、掛け算で作った値と、(a, n) の足し算で作った値とで比べる（全 512 マス）
   c. 書いたファイルを、作るときとは別の読み方（走行系の読み込みの規則）で読み直し、全マスの値が同じこと、仮数が有効 1 ビットであること
使い方: python3 このファイル make"""
import hashlib, itertools, re, sys, time
from pathlib import Path
HERE = Path(__file__).resolve().parent; F = HERE.parent
KEPT = F / "exact_cells_8_phases_times_power_of_2_enumeration_of_2x2x2_states_closed_under_tri_20261226" / "results" / "states_kept_never_fail_not_all_zero_not_real_equivalent.tsv"
PACKED = F / "unified_engine_v2" / "bitexact_v1_1_from_v0_8_complex_cells_normalization_by_parameter" / "packed_lib_product_states_of_2x2x2_levels_state_files_engine_and_readout_keep_equals_prec_for_bitexact_v1_1_20261226.py"
N = 8; PREC_BITS = 576
C2 = list(itertools.product(range(2), repeat=3))

def sha(b): return hashlib.sha256(b).hexdigest()

# ---- 2×2×2 の状態を読む ----
def level_from_index(stage, s):
    """数え上げプログラムの番号の付け方（stage_states）と同じ。段 A: 8 進の桁 v が a = v >> 1、n = v & 1。段 B: 先頭 2 マスは 1、残りは 20 進の桁 v が a = v % 4、n = v // 4 − 2。"""
    if stage == "A":
        L = []
        for c in range(8): v = (s // 8 ** (7 - c)) % 8; L.append((v >> 1, v & 1))
        return L
    L = [(0, 0), (0, 0)]
    for d in range(6): v = (s // 20 ** (5 - d)) % 20; L.append((v % 4, v // 4 - 2))
    return L
def codes_step0(L):
    a0, n0 = L[0]; return " ".join(str(((a - a0) & 3) + 4 * (n - n0)) for (a, n) in L)
def phase_period(tail):
    for p in (1, 2, 4, 8):
        if all(tail[i] == tail[i + p] for i in range(8 - p)): return p
    return 8
def choose(rows, stage, pred):
    c = [r for r in rows if r[0] == stage and pred(r)]; assert c, "no row of the table fits the condition"
    r = min(c, key=lambda r: int(r[1])); L = level_from_index(stage, int(r[1]))
    assert codes_step0(L) == r[6], "cells read from the index do not agree with the table"   # 確かめ a
    return L, f"stage {stage} index {r[1]} (smallest index of {len(c)} rows that fit)"
def level_array_1():
    m = re.search(r"^A1 = \[([^\]]*)\]", PACKED.read_text(), re.M); assert m; v = [int(t) for t in m.group(1).split(",")]
    assert len(v) == 8 and all(t in (1, -1) for t in v); return [(0, 0) if t == 1 else (2, 0) for t in v], f"array 1 = {v} (line A1 of packed_lib)"

# ---- 値: (x, y, s) は (x + i y) 2^s、x, y は 0 か ±1 ----
def unit(a, n):
    """i^a (1+i)^n。(1+i)^2 = 2i なので (1+i)^n = (2i)^h (1+i)^r（n = 2h + r、r = 0, 1。n が負でも python の // と % でこの形になる）。"""
    h = n // 2; x, y = (1, 1) if n % 2 else (1, 0)
    for _ in range((a + h) % 4): x, y = -y, x
    return x, y, h
def gmul(u, v):
    x = u[0] * v[0] - u[1] * v[1]; y = u[0] * v[1] + u[1] * v[0]; s = u[2] + v[2]
    while x % 2 == 0 and y % 2 == 0: x //= 2; y //= 2; s += 1   # (1+i)(1+i) = 2i などを 0・±1 の形に戻す（x = y = 0 にはならない）
    return x, y, s
def sub(i, j, k, b): return C2.index(((i >> b) & 1, (j >> b) & 1, (k >> b) & 1))
def product_state(L):
    U = [unit(a, n) for (a, n) in L]; T = {}
    for i, j, k in itertools.product(range(N), repeat=3):
        byprod = gmul(gmul(U[sub(i, j, k, 2)], U[sub(i, j, k, 1)]), U[sub(i, j, k, 0)])
        a = sum(L[sub(i, j, k, b)][0] for b in (2, 1, 0)); n = sum(L[sub(i, j, k, b)][1] for b in (2, 1, 0))
        assert byprod == unit(a, n), "product and sum of (a, n) differ"   # 確かめ b
        assert all(t in (0, 1, -1) for t in byprod[:2]) and (byprod[0] or byprod[1])
        T[(i, j, k)] = (byprod, (a % 4, n))
    return T

# ---- ファイルを書く ----
def file_bytes(T):
    real_only = all(v[0][1] == 0 for v in T.values()); rows = []
    tok = lambda x, s: "0 0" if x == 0 else f"{'-' if x < 0 else ''}0.8@0 {s + 1}"
    for c in sorted(T):
        (x, y, s), _ = T[c]; rows.append(f"{c[0]} {c[1]} {c[2]} {tok(x, s)}" + ("" if real_only else f" {tok(y, s)}") + "\n")
    fmt = "BIGEXP_HEX" if real_only else "BIGEXP_COMPLEX_HEX"
    return (f"# TRI_BIGEXP_STATE_V1\n# MANTISSA_FULL_LIMBS 1\nN {N}\nPREC_BITS {PREC_BITS}\nTAU 0\nE_DEC 0\nNZ {len(rows)}\nFORMAT {fmt}\n" + "".join(rows)).encode(), fmt

# ---- 書いたファイルを走行系の読み込みの規則で読み直す（確かめ c）----
def read_token(m_tok, e_tok):
    """仮数の文字 [-]H[.H][@[+-]D] は 符号 × (16 進の数字を 1 つの整数として) × 16^(D − 小数点以下の桁数)。値 = 仮数 × 2^(e_tok)。戻り値は (±1 か 0, 2 の指数, 有効ビット数)。"""
    if m_tok == "0": assert e_tok == "0"; return 0, 0, 0
    neg = m_tok[0] == "-"; body = m_tok[1:] if neg else m_tok; mant, _, ex = body.partition("@"); ip, _, fp = mant.partition(".")
    v = int(ip + fp, 16); assert v > 0; s = int(e_tok) + 4 * ((int(ex) if ex else 0) - len(fp)); low = (v & -v).bit_length() - 1
    assert v >> low == 1, "a mantissa has more than 1 significant bit"; return (-1 if neg else 1), s + low, (v >> low).bit_length()
def check_file(path, T):
    lines = path.read_text().split("\n"); assert lines[:2] == ["# TRI_BIGEXP_STATE_V1", "# MANTISSA_FULL_LIMBS 1"]
    head = [l.split(" ") for l in lines[2:8]]; assert [h[0] for h in head] == ["N", "PREC_BITS", "TAU", "E_DEC", "NZ", "FORMAT"]
    assert head[0][1] == "8" and head[2][1] == "0" and head[3][1] == "0"; fmt = head[5][1]; seen = []; maxbits = 0
    for l in lines[8:]:
        if not l: continue
        t = l.split(" "); c = (int(t[0]), int(t[1]), int(t[2])); assert len(t) == (5 if fmt == "BIGEXP_HEX" else 7)
        re_ = read_token(t[3], t[4]); im_ = read_token(t[5], t[6]) if fmt != "BIGEXP_HEX" else (0, 0, 0)
        (x, y, s), _ = T[c]
        assert (re_[0], im_[0]) == (x, y) and (x == 0 or re_[1] == s) and (y == 0 or im_[1] == s), f"cell {c} read back differently"
        seen.append(c); maxbits = max(maxbits, re_[2], im_[2])
    assert seen == sorted(T) and int(head[4][1]) == len(seen) == N ** 3; return maxbits

def main():
    if len(sys.argv) < 2 or sys.argv[1] != "make": print(__doc__); return
    (HERE / "init").mkdir(exist_ok=True); rows = [l.rstrip("\n").split("\t") for l in open(KEPT)][1:]
    sets = [("set_1_real_control_array_1", level_array_1()),
            ("set_2_shape_period_1_phase_fixed", choose(rows, "A", lambda r: r[2] == "0" and r[3] == "1" and r[4] == "0" and phase_period(r[5]) == 1)),
            ("set_3_shape_period_2_phase_period_8", choose(rows, "A", lambda r: r[2] == "0" and r[3] == "2" and r[4] == "0" and phase_period(r[5]) == 8)),
            ("set_4_cells_of_different_sizes", choose(rows, "B", lambda r: r[2] == "0" and r[4] == "0" and any(int(v) // 4 != 0 for v in r[7].split()))),
            ("set_5_zero_cells_at_the_end_of_the_2x2x2_enumeration", choose(rows, "A", lambda r: r[2] != "0"))]
    out = [f"made {time.strftime('%Y-%m-%d %H:%M:%S')}; no Tri is computed by this program", "inputs:"]
    for p in (KEPT, PACKED): out.append(f"   sha256 {sha(p.read_bytes())}  {p.relative_to(F)}")
    table = ["set\tsource_of_the_2x2x2_state\tcells_a_n_000_to_111\tfile\tFORMAT\tNZ\treal_part_not_zero\timaginary_part_not_zero\tcells_by_phase_in_eighths_of_a_turn_0_to_7\tcells_by_exponent_n_of_1_plus_i\tsha256"]
    for name, (L, source) in sets:
        T = product_state(L); data, fmt = file_bytes(T); path = HERE / "init" / f"{name}.tri2"; path.write_bytes(data); maxbits = check_file(path, T)
        n_re = sum(1 for v in T.values() if v[0][0]); n_im = sum(1 for v in T.values() if v[0][1])
        by_phase = [sum(1 for v in T.values() if (v[1][1] + 2 * v[1][0]) % 8 == p) for p in range(8)]
        ns = sorted({v[1][1] for v in T.values()}); by_n = " ".join(f"{n}:{sum(1 for v in T.values() if v[1][1] == n)}" for n in ns)
        cells = " ".join(f"({a},{n})" for (a, n) in L)
        table.append("\t".join([name, source, cells, f"init/{name}.tri2", fmt, str(len(T)), str(n_re), str(n_im), " ".join(map(str, by_phase)), by_n, sha(data)]))
        out += [f"== {name} ==", f"   2x2x2 state: {source}", f"   cells (a, n) 000..111, value i^a (1+i)^n: {cells}",
                f"   file init/{name}.tri2: {fmt}, {len(T)} cells, real part not zero {n_re}, imaginary part not zero {n_im}",
                f"   cells by phase (0/8 .. 7/8 of a turn): {by_phase}", f"   cells by exponent n of (1+i): {by_n}",
                f"   checks a, b, c passed; longest mantissa read back: {maxbits} bit", f"   sha256 {sha(data)}", ""]
    (HERE / "initial_value_sets.tsv").write_text("\n".join(table) + "\n"); (HERE / "make_log.txt").write_text("\n".join(out) + "\n"); print("\n".join(out))
main()
