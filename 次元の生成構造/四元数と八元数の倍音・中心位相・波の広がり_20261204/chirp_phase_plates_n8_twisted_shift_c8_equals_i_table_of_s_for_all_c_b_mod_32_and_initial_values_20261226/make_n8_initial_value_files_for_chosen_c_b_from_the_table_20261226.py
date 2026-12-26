#!/usr/bin/env python3
"""N = 8 の初期値ファイルを、表（results/table_of_s_for_all_c_b.tsv）の中の指定した (c, b) について作る。2026-12-26
Tri は計算しない。歩も進めない。使うのは整数だけ。

作るもの: (c, b) = (1, 3) と (1, 15) の 2 つ（木原さんの指示: まず 2 種類）。
   (1, 3)  : 8 枚の板の位相が全部違い、S = i^a (1+i)^n C^s の s が 0 でない（表の all_three = 1）
   (1, 15) : 8 枚の板の位相が全部違い、s = 0（表の cond1 = cond2 = 1、cond3 = 0）。対照
置き方:   板 p を M_p = C^(m_p) とし、T[i][p][k] = (M_p) の (i, k) 成分。m_p は表の m の列から読む（このプログラムでは計算し直さない）。
          C は表のプログラムと同じ行列（C e_k = e_{k+1}、C e_7 = i e_0、C^8 = i）。表のプログラムの関数を読み込んで使う。
ファイル: 走行系 bitexact_v1_1 が読めることを前任者が確かめた形式（12/26 の 5 組と同じ書き方）。
          値 = 仮数 × 2^e。±1 は仮数 ±0.8@0（16 進の 0.8 = 1/2）と e = 1。0 の部分は "0 0"。マスは (i, j, k) の昇順。FORMAT BIGEXP_COMPLEX_HEX。
          この 2 つのファイルが走行系で読めることは、このプログラムでは確かめていない。
確かめ（Tri は使わない。8×8 の行列の積と和だけ）:
   a. 書いたファイルを、書くときとは別の読み方（走行系の読み込みの規則）で読み直し、板 8 枚を作り直す。それが C を m_p 回掛けたものと同じこと
   b. 読み直した板 8 枚が、どの 2 枚も交換すること（S の式の前提）
   c. 読み直した板の Σ_p M_p² が、表の a・n・s から作った i^a (1+i)^n C^s と同じこと
   d. 値のあるマスが 64 個で、全部 ±1 か ±i であること
使い方: python3 このファイル make"""
import hashlib, importlib.util, sys, time
from pathlib import Path
HERE = Path(__file__).resolve().parent; TABLE = HERE / "results" / "table_of_s_for_all_c_b.tsv"; TABLE_PY = next(HERE.glob("table_of_s_*.py"))
CHOSEN = [(1, 3, "moving_pattern"), (1, 15, "control_pattern_does_not_move")]; N = 8; PREC_BITS = 576
spec = importlib.util.spec_from_file_location("table_program", TABLE_PY); tp = importlib.util.module_from_spec(spec); spec.loader.exec_module(tp)
def sha(b): return hashlib.sha256(b).hexdigest()

def file_bytes(plates):
    tok = lambda x: "0 0" if x == 0 else f"{'-' if x < 0 else ''}0.8@0 1"; rows = []
    for i in range(N):
        for p in range(N):
            for k in range(N):
                v = plates[p][i][k]
                if v != (0, 0): rows.append(f"{i} {p} {k} {tok(v[0])} {tok(v[1])}\n")
    return (f"# TRI_BIGEXP_STATE_V1\n# MANTISSA_FULL_LIMBS 1\nN {N}\nPREC_BITS {PREC_BITS}\nTAU 0\nE_DEC 0\nNZ {len(rows)}\nFORMAT BIGEXP_COMPLEX_HEX\n" + "".join(rows)).encode()
def read_token(m_tok, e_tok):
    """走行系の読み込みの規則: 仮数 [-]H[.H][@[+-]D] = 符号 × (16 進の数字を 1 つの整数として) × 16^(D − 小数点以下の桁数)、値 = 仮数 × 2^(e_tok)。整数でなければ止まる。"""
    if m_tok == "0": assert e_tok == "0"; return 0
    neg = m_tok[0] == "-"; body = m_tok[1:] if neg else m_tok; mant, _, ex = body.partition("@"); ip, _, fp = mant.partition(".")
    v = int(ip + fp, 16); sh = int(e_tok) + 4 * ((int(ex) if ex else 0) - len(fp)); assert v > 0
    val = v << sh if sh >= 0 else v >> -sh; assert (val << -sh if sh < 0 else val >> sh) == v, "not an integer"; return -val if neg else val
def read_plates(path):
    L = path.read_text().split("\n"); assert L[:2] == ["# TRI_BIGEXP_STATE_V1", "# MANTISSA_FULL_LIMBS 1"] and L[2] == "N 8" and L[4] == "TAU 0" and L[5] == "E_DEC 0" and L[7] == "FORMAT BIGEXP_COMPLEX_HEX"
    plates = [[[(0, 0)] * N for _ in range(N)] for _ in range(N)]; seen = []
    for l in L[8:]:
        if not l: continue
        t = l.split(" "); assert len(t) == 7; i, p, k = int(t[0]), int(t[1]), int(t[2]); plates[p][i][k] = (read_token(t[3], t[4]), read_token(t[5], t[6])); seen.append((i, p, k))
    assert seen == sorted(seen) and len(set(seen)) == len(seen) and L[6] == f"NZ {len(seen)}"; return plates, len(seen)

def main():
    if len(sys.argv) < 2 or sys.argv[1] != "make": print(__doc__); return
    (HERE / "init").mkdir(exist_ok=True); head, *lines = [l.split("\t") for l in TABLE.read_text().split("\n") if l]; col = {h: n for n, h in enumerate(head)}
    C = tp.matrix_C(); I8 = [[(1, 0) if i == j else (0, 0) for j in range(N)] for i in range(N)]
    out = [f"made {time.strftime('%Y-%m-%d %H:%M:%S')}; no Tri is computed", f"inputs: sha256 {sha(TABLE.read_bytes())}  results/{TABLE.name}", f"        sha256 {sha(TABLE_PY.read_bytes())}  {TABLE_PY.name}", ""]
    listing = ["file\tc\tb\tm_p_in_32nds_of_a_turn\tS_as_a_n_s\tcond1\tcond2\tcond3\tNZ\tsha256"]
    for c, b, label in CHOSEN:
        r = next(l for l in lines if l[col["c"]] == str(c) and l[col["b"]] == str(b)); m = [int(t) for t in r[col["m"]].split()]
        flags = (r[col["cond1_all_phases_distinct"]], r[col["cond2_S_kept_form"]], r[col["cond3_pattern_moves"]])
        assert flags == (("1", "1", "1") if label == "moving_pattern" else ("1", "1", "0")), "the row of the table is not of the kind stated for this file"
        expect = []
        for mp in m:
            M = I8
            for _ in range(mp): M = tp.mmul(M, C)
            expect.append(M)
        name = f"chirp_c_{c}_b_{b}_{label}.tri2"; path = HERE / "init" / name; path.write_bytes(file_bytes(expect))
        plates, nz = read_plates(path); assert plates == expect                                                           # 確かめ a
        assert all(tp.mmul(plates[p], plates[q]) == tp.mmul(plates[q], plates[p]) for p in range(N) for q in range(p))        # 確かめ b
        S = [[(0, 0)] * N for _ in range(N)]
        for M in plates: S = tp.madd(S, tp.mmul(M, M))
        a, n, s = int(r[col["a"]]), int(r[col["n"]]), int(r[col["s"]]); G = I8
        for _ in range(a): G = tp.mmul(G, [[(0, 1) if i == j else (0, 0) for j in range(N)] for i in range(N)])
        for _ in range(n): G = tp.mmul(G, [[(1, 1) if i == j else (0, 0) for j in range(N)] for i in range(N)])
        for _ in range(s): G = tp.mmul(G, C)
        assert S == G                                                                                                     # 確かめ c
        vals = [plates[p][i][k] for p in range(N) for i in range(N) for k in range(N) if plates[p][i][k] != (0, 0)]
        assert nz == 64 == len(vals) and all(v in ((1, 0), (-1, 0), (0, 1), (0, -1)) for v in vals)                        # 確かめ d
        cnt = {v: vals.count(v) for v in ((1, 0), (-1, 0), (0, 1), (0, -1))}; h = sha(path.read_bytes())
        out += [f"== init/{name} ==", f"   (c, b) = ({c}, {b}); m_p = {m} (32nds of a turn); S = i^{a} (1+i)^{n} C^{s} (from the table)",
                f"   cells not zero {nz} of 512; values 1: {cnt[(1, 0)]}, -1: {cnt[(-1, 0)]}, i: {cnt[(0, 1)]}, -i: {cnt[(0, -1)]}", "   checks a, b, c, d passed", f"   sha256 {h}", ""]
        listing.append("\t".join([f"init/{name}", str(c), str(b), " ".join(map(str, m)), f"{a} {n} {s}", *flags, str(nz), h]))
    (HERE / "initial_value_files.tsv").write_text("\n".join(listing) + "\n"); (HERE / "make_log.txt").write_text("\n".join(out) + "\n"); print("\n".join(out))
if __name__ == "__main__": main()
