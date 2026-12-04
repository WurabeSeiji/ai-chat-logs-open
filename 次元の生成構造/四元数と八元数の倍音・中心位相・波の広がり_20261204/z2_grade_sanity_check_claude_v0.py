#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Z2^3 x Z2^3 の類ごとのエネルギー配分の下調べ（Claude Code、2026-12-04）。

目的：Antigravity へ測定を頼む前に、測る量が定義どおり取れることだけを数点で確かめる。
全時点の正式な測定はこのスクリプトの役目ではない。

定義：N=64 の添字を (外側 a, 内側 b) = (idx // 8, idx % 8) に分ける。
成分 U[i, j, k] の類を (i1 ^ j1 ^ k1, i2 ^ j2 ^ k2) とする（^ はビットごとの排他的論理和）。
ケーリー＝ディクソン基底では e_a e_b = ± e_{a^b} なので、T0 = O8 (x) O8 は全成分が類 (0, 0)。
Tri は 3 重の積で、p, q, r が 2 回ずつ現れるため、出力の類は 3 つの入力の類の排他的論理和になる。

入力：../三次元正方配列の積と自己無撞着_20261127/results/tri_loop_n64_tau10000_case{1,2}_control_states.npz
出力：標準出力（z2_grade_sanity_check_claude_v0.txt に保存）
実行：/usr/bin/python3 z2_grade_sanity_check_claude_v0.py > z2_grade_sanity_check_claude_v0.txt
"""
import os
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
RES = os.path.join(HERE, "..", "三次元正方配列の積と自己無撞着_20261127", "results")
idx = np.arange(8)
G3 = idx[:, None, None] ^ idx[None, :, None] ^ idx[None, None, :]


def grades(U):
    E = (U.reshape(8, 8, 8, 8, 8, 8) ** 2).transpose(0, 2, 4, 1, 3, 5)  # 外側 (i1,j1,k1)、内側 (i2,j2,k2)
    out = np.zeros((8, 8))
    for go in range(8):
        s = E[G3 == go].sum(axis=0)
        for gi in range(8):
            out[go, gi] = s[G3 == gi].sum()
    return out / out.sum()


POINTS = ((2, [0, 88, 124, 1000, 6000, 6531, 10000]), (1, [0, 19, 26, 51, 10000]))
for case, taus in POINTS:
    z = np.load(os.path.join(RES, f"tri_loop_n64_tau10000_case{case}_control_states.npz"))
    for t in taus:
        G = grades(z[f"U_tau{t}"])
        print(f"case {case} tau {t}  厳密に 0 でない類の数: {int((G != 0).sum())}  1e-20 を超える類の数: {int((G > 1e-20).sum())}")
        print("  外側の類ごとの和:", " ".join(f"{v:.6f}" for v in G.sum(axis=1)))
        print("  内側の類ごとの和:", " ".join(f"{v:.6f}" for v in G.sum(axis=0)))
        print(f"  外側 {{0,1,2,3}} の和: {G[:4].sum():.6f}   外側 {{4,5,6,7}} の和: {G[4:].sum():.6f}")
