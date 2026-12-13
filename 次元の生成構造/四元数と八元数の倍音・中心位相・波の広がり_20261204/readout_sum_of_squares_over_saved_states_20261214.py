#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""保存済みの状態ファイルから Σ x_n²（全マスの 2 乗の和）を読む（2026-12-14）。

走行はしない。状態ファイル（BIGEXP_HEX）を読むだけ。

状態ファイルの 1 マスの値は  x = ±(仮数) × 2^(4·e16 + e2) × 2^E  （E はヘッダの E_DEC）。
したがって  Σ x² = 2^(2E) × Σ (仮数 × 2^(4·e16+e2))²。

出すもの（保存した歩ごと）：
  L       = log2(Σ x²) = 2E + log2(Σ (仮数×2^指数)²)
  L / 3^τ （Tri は 3 次なので、値の対数が 1 歩に 3 倍になるなら、この比が動かない）
  前の保存歩との L/3^τ の相対差

和は Python の整数で厳密にとる。最大の指数より DROP_BITS ビット以上小さいマスは和に入れない
（入れなかった個数を出す。相対的な寄与は 2^(-2·DROP_BITS) 以下）。

使い方：
  python3 readout_sum_of_squares_over_saved_states_20261214.py
出力：
  results/readout_sum_of_squares_over_saved_states_20261214.txt / .tsv
"""
import glob
import os
import sys

from mpmath import mp

HERE = os.path.dirname(os.path.abspath(__file__))
RUNS = [
    ("N64", "unified_engine_v2/bigexp_v0_1/runs/n64_bg_generation_states_to_tau5000_20261212/I1_prec512/states"),
    ("N512_stage1", "unified_engine_v2/bigexp_v0_3_sparse_fullsave/runs/n512_uniform_thin_seed_tau5000_20261212/stage1_tau0_to_400/states"),
    ("N512_stage2", "unified_engine_v2/bigexp_v0_3_sparse_fullsave/runs/n512_uniform_thin_seed_tau5000_20261212/stage2_tau400_to_5000/states"),
]
DROP_BITS = 4096
mp.prec = 12000


def read_state(path):
    """戻り値 (N, tau, E, [(仮数の整数, 2 の指数)])。値 = 仮数 × 2^指数 × 2^E。"""
    N = tau = E = None
    cells = []
    with open(path, "r", encoding="ascii") as f:
        for line in f:
            c = line[0]
            if c == "#":
                continue
            if c.isalpha():
                k, _, v = line.partition(" ")
                if k == "N":
                    N = int(v)
                elif k == "TAU":
                    tau = int(v)
                elif k == "E_DEC":
                    E = int(v)
                continue
            p = line.split()
            tok = p[3]
            if tok[0] in "+-":
                tok = tok[1:]
            mant, _, e16 = tok.partition("@")
            hx = mant[2:]
            m = int(hx, 16)
            if m == 0:
                continue
            cells.append((m, 4 * int(e16) + int(p[4]) - 4 * len(hx)))
    return N, tau, E, cells


def sum_sq(cells):
    """Σ (m·2^e)² = S × 2^(2·emin_kept) を厳密に。戻り値 (S, 2·emin_kept, 入れた個数, 入れなかった個数)。"""
    top = max(e + m.bit_length() for m, e in cells)
    kept = [(m, e) for m, e in cells if e + m.bit_length() > top - DROP_BITS]
    emin = min(e for _, e in kept)
    S = 0
    for m, e in kept:
        S += (m * m) << (2 * (e - emin))
    return S, 2 * emin, len(kept), len(cells) - len(kept)


def main():
    os.makedirs(os.path.join(HERE, "results"), exist_ok=True)
    base = os.path.join(HERE, "results", "readout_sum_of_squares_over_saved_states_20261214")
    lines = []
    rows = ["run\ttau\tcells_nonzero\tcells_in_sum\tcells_dropped\tL_bitlen\tL_sign\tL_first_digits\tL_over_3pow_tau\trel_change_log2"]

    def P(s=""):
        print(s, flush=True)
        lines.append(s)

    P("# readout_sum_of_squares_over_saved_states_20261214.py")
    P(f"# L = log2(Σ x²)。DROP_BITS = {DROP_BITS}、mpmath の精度 {mp.prec} ビット")
    seen = set()
    for name, rel in RUNS:
        files = sorted(glob.glob(os.path.join(HERE, rel, "state_tau_*.tri2")))
        P()
        P(f"== {name}：{rel}（{len(files)} 個）==")
        P("  τ / 和に入れたマス / L の符号とビット数 / L（先頭）/ L÷3^τ / 前の保存歩との相対差（log2）")
        prev = None
        for path in files:
            N, tau, E, cells = read_state(path)
            if (N, tau) in seen:      # τ=400 は段 1 と段 2 の両方にある
                continue
            seen.add((N, tau))
            S, e2, nk, nd = sum_sq(cells)
            L = mp.mpf(2 * E + e2) + mp.log(S, 2)
            q = L / mp.mpf(3) ** tau
            rel_s = ""
            if prev is not None and prev != 0:
                d = abs(q - prev) / abs(prev)
                rel_s = "0" if d == 0 else f"{float(mp.log(d, 2)):.1f}"
            prev = q
            sign = "+" if L > 0 else ("-" if L < 0 else "0")
            blen = int(mp.floor(mp.log(abs(L), 2))) + 1 if L != 0 else 0
            L_s = mp.nstr(L, 12)
            q_s = mp.nstr(q, 30)
            P(f"  {tau:5d}  {nk:7d}  {sign}{blen:5d}  {L_s:>22s}  {q_s}  {rel_s}")
            rows.append(f"{name}\t{tau}\t{len(cells)}\t{nk}\t{nd}\t{blen}\t{sign}\t{L_s}\t{q_s}\t{rel_s}")
    with open(base + ".txt", "w", encoding="utf-8") as f:
        f.write("\n".join(lines) + "\n")
    with open(base + ".tsv", "w", encoding="utf-8") as f:
        f.write("\n".join(rows) + "\n")
    P()
    P(f"出力：{os.path.relpath(base, HERE)}.txt / .tsv")


if __name__ == "__main__":
    sys.exit(main())
