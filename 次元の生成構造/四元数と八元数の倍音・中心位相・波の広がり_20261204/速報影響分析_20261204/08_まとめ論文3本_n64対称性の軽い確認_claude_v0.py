#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
影響分析 08（まとめ論文 3 本）のための軽い確認。Claude Code、2026-12-04。

既存の保存状態を読むだけで、新しい反復はしない。乱数なし。

  1. N=64（O8⊗O8、欠陥 (0,1,0)+1e-4）の τ=0〜200 の保存状態
     results/tri_loop_n64_tau10000_pre200_exact_states.npz について、
     初期値を変えない内側八元数の自己同型（e0, +e1 を固定する符号つき添字入れ替え）に対する
     不変性の破れ ||gU − U|| と、内側添字ごとのエネルギーを出す。
  2. Case 1（H の外側 (0,1,0) に +1e-4）の保存状態
     results/tri_loop_n64_tau10000_case1_control_states.npz について、
     外側の同じ自己同型に対する不変性の破れと、外側添字ごとのエネルギーを出す。
  3. 今日の N=8 対照実験の保存状態（欠陥あり I1、方法 A と方法 B）について、
     終状態（8 マス）の第 2 添字ごとのノルムとその比（8 マス厳密解の保存量に当たる量）を比べる。

実行: /usr/bin/python3 08_まとめ論文3本_n64対称性の軽い確認_claude_v0.py
出力: 08_まとめ論文3本_n64対称性の軽い確認_claude_v0.txt
"""
import itertools
import os
import re
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
TRI_DIR = os.path.join(os.path.dirname(os.path.dirname(HERE)), "三次元正方配列の積と自己無撞着_20261127")
sys.path.insert(0, TRI_DIR)
from bm_product_algebra_tables_v0 import make_mult_table  # noqa: E402

OUT = os.path.join(HERE, "08_まとめ論文3本_n64対称性の軽い確認_claude_v0.txt")
lines = []


def out(s=""):
    print(s, flush=True)
    lines.append(s)


def find_auts():
    O = np.array(make_mult_table(8), dtype=np.int64)
    auts = []
    for p in itertools.permutations(range(2, 8)):
        P = np.array((0, 1) + p)
        for sg in itertools.product((1, -1), repeat=6):
            s = np.array((1, 1) + sg)
            R = np.zeros_like(O)
            R[np.ix_(P, P, P)] = O * s[:, None, None] * s[None, :, None] * s[None, None, :]
            if np.array_equal(R, O):
                auts.append((tuple(int(x) for x in P), tuple(int(x) for x in s)))
    return auts


def act(U, perm, s, which):
    """which='inner' なら内側 8、'outer' なら外側 8 の 3 添字すべてに e_a -> s[a] e_perm[a] を施す。"""
    T = U.reshape(8, 8, 8, 8, 8, 8)  # (A, a, B, b, C, c)
    if which == "outer":
        T = np.transpose(T, (1, 0, 3, 2, 5, 4))
    P = np.array(perm)
    s = np.array(s, dtype=float)
    W = T * s[None, :, None, None, None, None] * s[None, None, None, :, None, None] * s[None, None, None, None, None, :]
    R = np.zeros_like(T)
    R[:, P[:, None, None], :, P[None, :, None], :, P[None, None, :]] = np.transpose(W, (1, 3, 5, 0, 2, 4))
    if which == "outer":
        R = np.transpose(R, (1, 0, 3, 2, 5, 4))
    return R.reshape(64, 64, 64)


def energy(U, which):
    T = (U.reshape(8, 8, 8, 8, 8, 8)) ** 2
    ax = (0, 2, 3, 4, 5) if which == "inner" else (1, 2, 3, 4, 5)
    return T.sum(axis=ax)


def scan(path, which, label):
    out("")
    out(f"--- {label}")
    out(f"    file: {os.path.basename(path)}  （{which} の自己同型で調べる）")
    z = np.load(path, allow_pickle=True)
    keys = [k for k in z.keys() if getattr(z[k], "shape", None) == (64, 64, 64)]
    keys.sort(key=lambda k: int(re.findall(r"\d+", k)[-1]))
    for k in keys:
        U = z[k].astype(np.float64)
        U = U / np.linalg.norm(U)
        d = max(np.linalg.norm(act(U, p, s, which) - U) for p, s in MOV[:16])
        e = energy(U, which)
        out(f"    {k:12s} 0でない成分={int(np.count_nonzero(U)):6d}  破れ max||gU-U||={d:.3e}  "
            f"{which}第1添字ごとのエネルギー={np.array2string(e, precision=4, suppress_small=True)}")


AUTS = find_auts()
MOV = [a for a in AUTS if {a[0][2], a[0][3]} != {2, 3}]
out("=" * 78)
out("N=64 保存状態の対称性の軽い確認（Claude Code、2026-12-04）")
out("=" * 78)
out(f"e0, +e1 を固定する八元数の自己同型（符号つき添字入れ替え）: {len(AUTS)} 個")
out(f"うち対 (2,3) を別の対へ移すもの: {len(MOV)} 個（破れの計算には先頭 16 個を使う）")
RES = os.path.join(TRI_DIR, "results")
scan(os.path.join(RES, "tri_loop_n64_tau10000_pre200_exact_states.npz"), "inner",
     "1. O8⊗O8 + (0,1,0)+1e-4 から H ができるまで（τ=0〜200）")
scan(os.path.join(RES, "tri_loop_n64_tau10000_case1_control_states.npz"), "outer",
     "2. Case 1（H の外側 (0,1,0) に +1e-4、τ=0〜10000）")

out("")
out("--- 3. N=8 対照実験（I1）の終状態：第 2 添字ごとのノルムと比（方法 A / 方法 B）")
N8 = os.path.join(os.path.dirname(HERE), "results", "tri_n8_pow2_scale_control_agy_v0_states.npz")
z8 = np.load(N8, allow_pickle=True)
for t in (100, 1000, 10000):
    for m, key in (("A", f"I1_A_tau{t}"), ("B", f"I1_B_M_tau{t}")):
        U = np.array(z8[key], dtype=float)
        U = U / np.linalg.norm(U)
        nj = np.sqrt((U ** 2).sum(axis=(0, 2)))
        nzj = [(j, float(nj[j])) for j in range(8) if nj[j] > 0]
        sup = sorted(set(np.argwhere(U != 0)[:, 0].tolist()))
        ratio = nzj[1][1] / nzj[0][1] if len(nzj) == 2 else float("nan")
        out(f"    τ={t:5d} 方法 {m}: 0でない成分={int(np.count_nonzero(U))}  第1添字の支持={sup}  "
            f"|M_0|={nzj[0][1]:.6f} |M_1|={nzj[1][1]:.6f}  比 |M_1|/|M_0|={ratio:.6f}")
open(OUT, "w", encoding="utf-8").write("\n".join(lines) + "\n")
