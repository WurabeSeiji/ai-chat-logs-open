"""整合性確認 群4 (No.78-86) の検算 (2026-12-08, Claude Code)

整合性確認_群4_No78-86.md で使った数を、保存データの読み取りと
台(非零の位置)の数え上げで再現する。乱数・浮動小数の走行は使わない。

A. 論文1の初期値 (H + 追加した状態) について、Tri の台の伝播を
   「打ち消しを無視した上限」として τ=0..12 まで数え上げる。
   md 1.3 節の導出 (到達できる位置 8|S_B| 個、成分数 512 + 64|S_B|) の確認。
B. 今日の保存ログから成長率を読む:
   B1. N=8 I1 の d=1 側の最大の指数 (runs_seed_support_console_20261208.log)
   B2. N=64 I0 の丸めの広がり (runs_i0_rounding_spread_console_20261208.log)
C. 精度の地平の見積もり prec / log2(3)。

実行: python3 check_group4_20261208.py > check_group4_20261208_output.txt
"""
import ast
import math
import os
import re
from collections import defaultdict

HERE = os.path.dirname(os.path.abspath(__file__))
BASE = os.path.abspath(os.path.join(HERE, "..", ".."))  # bigexp_v0_2_sparse


# ---------- A. 台の伝播 ----------
def tri_support(S):
    """S: set of (i,j,k). 返り値: Tri(T) の台の上限 (打ち消しを無視)。
    Tri(T)_{ijk} = sum_{p,q,r} T_{ipq} T_{qjr} T_{rpk}"""
    by_first = defaultdict(list)  # q -> [(j, r)]   (第2因子 T_{qjr})
    by_rp = defaultdict(list)     # (r, p) -> [k]   (第3因子 T_{rpk})
    for (a, b, c) in S:
        by_first[a].append((b, c))
        by_rp[(a, b)].append(c)
    out = set()
    for (i, p, q) in S:                 # 第1因子 T_{ipq}
        for (j, r) in by_first[q]:
            for k in by_rp.get((r, p), ()):
                out.add((i, j, k))
    return out


def initial_support(slices_B, d):
    """H: 外側 O8 の台 (C = A^B) x 内側 a,c in {2,3}, b in {0,1}
    追加した状態: 外側 A,B,C < d, C = A^B, B in slices_B x 内側 a,c in {2,3}, b in {4,5}"""
    S = set()
    for A in range(8):
        for B in range(8):
            C = A ^ B
            for a in (2, 3):
                for c in (2, 3):
                    for b in (0, 1):
                        S.add((8 * A + a, 8 * B + b, 8 * C + c))
    for A in range(d):
        for B in slices_B:
            C = A ^ B
            if C >= d:
                continue
            for a in (2, 3):
                for c in (2, 3):
                    for b in (4, 5):
                        S.add((8 * A + a, 8 * B + b, 8 * C + c))
    return S


def describe(S):
    probe = [(i, j, k) for (i, j, k) in S if (j % 8) in (4, 5)]
    bg = [(i, j, k) for (i, j, k) in S if (j % 8) in (0, 1)]
    other = len(S) - len(probe) - len(bg)
    pos = {(i // 8, j // 8, k // 8) for (i, j, k) in probe}
    offdiag = [p for p in pos if (p[0] >= 4) != (p[2] >= 4)]
    Bset = sorted({p[1] for p in pos})
    inner_ac = sorted({(i % 8, k % 8) for (i, j, k) in S})
    d_out = sorted({(i // 8) ^ (j // 8) ^ (k // 8) for (i, j, k) in S})
    return dict(nz=len(S), bg=len(bg), probe=len(probe), other=other,
                probe_positions=len(pos), offdiag_positions=len(offdiag),
                probe_B=Bset, inner_ac=inner_ac, outer_d=d_out)


def part_A():
    print("=== A. 論文1の系の台の伝播 (打ち消しを無視した上限) ===")
    cases = [("R1", 1, [0]), ("C2", 2, [0, 1]), ("H4", 4, [0, 1, 2, 3]),
             ("O8", 8, list(range(8))), ("H4_phi180", 4, [0, 2, 3])]
    for name, d, sl in cases:
        S = initial_support([B for B in sl], d)
        print(f"-- {name}: tau=0 {describe(S)}")
        for tau in range(1, 13):
            S = tri_support(S)
            if tau in (1, 2, 3, 12):
                print(f"   tau={tau} {describe(S)}")
        exp_pos = 8 * len(sl)
        print(f"   予想: 位置 8|S_B| = {exp_pos}, 成分数 512 + 64|S_B| = {512 + 64 * len(sl)}")


# ---------- B. ログからの成長率 ----------
def part_B():
    print("\n=== B1. N=8 I1 の d=1 側の最大の 2 進指数 (runs_seed_support_console_20261208.log) ===")
    path = os.path.join(BASE, "runs_seed_support_console_20261208.log")
    rows = {}
    with open(path) as f:
        for line in f:
            m = re.match(r"^(\d+) (\d+) (\{.*\})\s*$", line)
            if not m or m.group(1) != "8":
                continue
            dct = ast.literal_eval(m.group(3))
            rows[int(m.group(2))] = dct["exp2_max_by_d"]["1"]
    for t in sorted(rows):
        print(f"   tau={t:3d} exp2_max(d=1) = {rows[t]}")
    t0, t1 = 2, 20
    rate = (rows[t1] - rows[t0]) / (t1 - t0)
    print(f"   tau {t0}->{t1}: {rate:.4f} ビット/歩 = {2 ** rate:.4f} 倍/歩 (5/3 は {math.log2(5 / 3):.4f} ビット)")

    print("\n=== B2. N=64 I0 の丸めの広がり (runs_i0_rounding_spread_console_20261208.log) ===")
    path = os.path.join(BASE, "runs_i0_rounding_spread_console_20261208.log")
    spread = {}
    with open(path) as f:
        for line in f:
            m = re.match(r"^N64 256 (\d+) (\{.*\})\s*$", line)
            if not m:
                continue
            dct = ast.literal_eval(m.group(2))
            v = dct["rel_spread_log2"]
            if v != "exact":
                spread[int(m.group(1))] = float(v)
    for t in sorted(spread):
        print(f"   tau={t:3d} rel_spread_log2 = {spread[t]}")
    a, b = 200, 500
    print(f"   tau {a}->{b}: {(spread[b] - spread[a]) / (b - a):.4f} ビット/歩")
    a, b = 10, 500
    print(f"   tau {a}->{b}: {(spread[b] - spread[a]) / (b - a):.4f} ビット/歩")


# ---------- C. 精度の地平 ----------
def part_C():
    print("\n=== C. 精度の地平 prec / log2(3) ===")
    l3 = math.log2(3)
    print(f"   log2(3) = {l3:.4f} ビット/歩, log10(3) = {math.log10(3):.4f} 桁/歩")
    for prec in (53, 256, 512, 1024, 2048):
        print(f"   prec={prec:5d}: {prec / l3:.1f} 歩")
    print(f"   論文1 表2-3 の差 約160歩 -> 256/160 = {256 / 160:.3f} ビット/歩")
    print(f"   12/6 first_k_diff=164 -> 256/164 = {256 / 164:.3f} ビット/歩")
    print(f"   今日の F8 1024ビットで tau<670 -> 1024/670 = {1024 / 670:.3f} ビット/歩")
    print(f"   論文1 図2-2: 512ビットで tau=100 -> 300 に 10^-122.4 -> 10^-27.4: "
          f"{(122.4 - 27.4) / 200:.4f} 桁/歩")
    print(f"   論文1 ||Tri|| 0.046874984236 vs 3/64: 相対差 {abs(0.046874984236 - 3 / 64) / (3 / 64):.3e}")
    print(f"   論文1 ||Tri|| 0.062499978982 vs 1/16: 相対差 {abs(0.062499978982 - 1 / 16) / (1 / 16):.3e}")


if __name__ == "__main__":
    part_A()
    part_B()
    part_C()
