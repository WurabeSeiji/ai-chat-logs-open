#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
影響分析 03 の軽い確認・追加分その 3（Claude Code、2026-12-04）。Part VII J3-1。
  [I1] フル J・D を種なしで 100 歩回した行き先が、対角 E1,E2,E3 の入れ替えで対称な点か、
       どれか 1 つを選んだ点か。丸めの入り方（最初のノルム割りの有無）で変わるか。
  [I2] J_off に (0,3,11) へ 1e-4 を足した摂動の差が、歩数とともに減るか（「自己修復」）。
実行: /usr/bin/python3 03_check_Part4to8_claude_v0d.py
出力: 03_check_Part4to8_claude_v0d.txt
"""
import os
import sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
PAPER = os.path.normpath(os.path.join(HERE, "..", "..", "三次元正方配列の積と自己無撞着_20261127"))
sys.path.insert(0, PAPER)

from bm_product_algebra_tables_v0 import make_mult_table  # noqa: E402
from tri_loop_large_crystal_v0 import tri_prod_fast  # noqa: E402
from tri_loop_part7_jordan_generations_v0 import build_j3o_tensors  # noqa: E402

lines = []


def log(s=""):
    print(s, flush=True)
    lines.append(s)


def step(U):
    P = tri_prod_fast(U)
    n = float(np.linalg.norm(P))
    return P / n, n


def main():
    O8 = np.array(make_mult_table(8), dtype=np.float64)
    J, D, J_off, _ = build_j3o_tensors(O8)

    log("[I1] フル J・D（種なし）の行き先")
    for name, T in [("J", J), ("D", D)]:
        for var, U0 in [("最初にノルムで割る", T / np.linalg.norm(T)), ("最初に割らない", T.copy()), ("最初に 3 倍する", 3.0 * T)]:
            U = U0.copy()
            hist = []
            for st in range(1, 101):
                U, n = step(U)
                if st in (5, 10, 20, 50, 100):
                    hist.append(f"τ={st}: ||P||={n:.6f} nnz={int(np.count_nonzero(U))}")
            diag = [float(U[i, i, i]) for i in range(3)]
            e_diag_block = float(np.sum(U[:3, :3, :3] ** 2))
            # rank-1 かどうか
            s = np.linalg.svd(U.reshape(27, 729), compute_uv=False)
            log(f"  {name}（{var}）: " + " | ".join(hist))
            log(f"      U[i,i,i] (i=E1,E2,E3) = {diag[0]:+.6f}, {diag[1]:+.6f}, {diag[2]:+.6f}; 対角 3×3×3 ブロックのエネルギー = {e_diag_block:.6f}; 特異値 s0={s[0]:.6f}, s1={s[1]:.3e}")

    log("\n[I2] J_off + 1e-4·δ(0,3,11) と J_off の差（符号を合わせたノルム）の歩数依存")
    T0 = J_off / np.linalg.norm(J_off)
    U = T0.copy()
    Up = T0.copy()
    Up[0, 3, 11] += 1e-4
    Up /= np.linalg.norm(Up)
    row = [f"τ=0: {float(np.linalg.norm(Up - U)):.3e}"]
    for st in range(1, 1001):
        U, _ = step(U)
        Up, npn = step(Up)
        if st in (1, 2, 10, 50, 100, 200, 500, 1000):
            sgn = 1.0 if float(np.sum(Up * U)) >= 0 else -1.0
            row.append(f"τ={st}: {float(np.linalg.norm(sgn * Up - U)):.3e} (||P||={npn:.6f})")
    log("  " + ", ".join(row))

    with open(os.path.join(HERE, "03_check_Part4to8_claude_v0d.txt"), "w", encoding="utf-8") as f:
        f.write("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
