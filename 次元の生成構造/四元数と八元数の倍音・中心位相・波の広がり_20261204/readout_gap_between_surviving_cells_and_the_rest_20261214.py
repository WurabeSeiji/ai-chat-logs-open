#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""残ったマスと落ちたマスの差を、頭打ちなしで読む（2026-12-14）。

走行はしない。保存済みの状態ファイル（BIGEXP_HEX）を読むだけ。
各マスの d = （最大のマスの log2|x|）−（そのマスの log2|x|）を整数で厳密に出す
（log2|x| は 仮数のビット長 + 2 の指数 で、誤差は 1 ビット未満。共通の E は差で消える）。
これまでの読出しは d を 10^30 で頭打ちにしていた。ここでは頭打ちにしない。

出すもの（保存した歩ごと）：
  残った側（d < MAIN_BITS）の個数
  落ちた側の d の最小・最大（log2 で表示）、
  落ちた側の log2(d) を小数 1 桁に丸めたときの段の数と、近い側から 6 段の個数
  前の保存歩からの log2(最小の d) の変化を歩数で割ったもの（1 歩に 3 乗で落ちるなら log2(3)=1.585）

出力：results/readout_gap_between_surviving_cells_and_the_rest_20261214.txt / .tsv
"""
import glob
import math
import os
from collections import Counter

HERE = os.path.dirname(os.path.abspath(__file__))
R512 = "unified_engine_v2/bigexp_v0_3_sparse_fullsave/runs/n512_uniform_thin_seed_tau5000_20261212"
RUNS = [
    ("N64", "unified_engine_v2/bigexp_v0_1/runs/n64_bg_generation_states_to_tau5000_20261212/I1_prec512/states"),
    ("N512", R512 + "/stage1_tau0_to_400/states"),
    ("N512", R512 + "/stage2_tau400_to_5000/states"),
]
MAIN_BITS = 4096


def log2int(n):
    """大きな整数 n > 0 の log2（浮動小数）。"""
    b = n.bit_length()
    if b <= 1000:
        return math.log2(n)
    return (b - 1000) + math.log2(n >> (b - 1000))


def read_exps(path):
    tau = None
    ex = []
    with open(path, "r", encoding="ascii") as f:
        for line in f:
            c = line[0]
            if c == "#":
                continue
            if c.isalpha():
                if line.startswith("TAU "):
                    tau = int(line[4:])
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
            ex.append(m.bit_length() - 4 * len(hx) + 4 * int(e16) + int(p[4]))
    return tau, ex


def main():
    base = os.path.join(HERE, "results", "readout_gap_between_surviving_cells_and_the_rest_20261214")
    lines, rows = [], ["run\ttau\tnonzero\tmain\trest\tlog2_dmin_rest\tlog2_dmax_rest\tlevels\tslope_per_step\tnearest_levels"]

    def P(s=""):
        print(s, flush=True)
        lines.append(s)

    P("# readout_gap_between_surviving_cells_and_the_rest_20261214.py")
    P(f"# 残った側 = d < {MAIN_BITS} ビット。落ちた側の d は log2 で表示（log2(d)=100 なら 2^100 ビット下）")
    seen, prev, last = set(), {}, None
    for name, rel in RUNS:
        if name != last:
            P()
            P(f"== {name} ==")
            P("  τ / 残った側 / 落ちた側 / log2(最小の d) / log2(最大の d) / 段の数 / 1 歩あたりの log2(最小の d) の変化 / 近い側の段（log2 d：個数）")
            last = name
        for path in sorted(glob.glob(os.path.join(HERE, rel, "state_tau_*.tri2"))):
            tau, ex = read_exps(path)
            if (name, tau) in seen:
                continue
            seen.add((name, tau))
            top = max(ex)
            ds = [top - e for e in ex]
            rest = [d for d in ds if d >= MAIN_BITS]
            nmain = len(ds) - len(rest)
            if not rest:
                P(f"  {tau:5d}  {nmain:7d}  {0:7d}  （落ちた側なし）")
                rows.append(f"{name}\t{tau}\t{len(ds)}\t{nmain}\t0\t\t\t0\t\t")
                continue
            lg = Counter(round(log2int(d), 1) for d in rest)
            lmin, lmax = log2int(min(rest)), log2int(max(rest))
            slope = ""
            if name in prev:
                pt, pl = prev[name]
                slope = f"{(lmin - pl) / (tau - pt):+.4f}"
            prev[name] = (tau, lmin)
            near = " ".join(f"{k:.1f}:{lg[k]}" for k in sorted(lg)[:6])
            P(f"  {tau:5d}  {nmain:7d}  {len(rest):7d}  {lmin:10.2f}  {lmax:10.2f}  {len(lg):4d}  {slope:>8s}  {near}")
            rows.append(f"{name}\t{tau}\t{len(ds)}\t{nmain}\t{len(rest)}\t{lmin:.4f}\t{lmax:.4f}\t{len(lg)}\t{slope}\t{near}")
    with open(base + ".txt", "w", encoding="utf-8") as f:
        f.write("\n".join(lines) + "\n")
    with open(base + ".tsv", "w", encoding="utf-8") as f:
        f.write("\n".join(rows) + "\n")


if __name__ == "__main__":
    main()
