#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
影響分析 03 の軽い確認・追加分その 2（Claude Code、2026-12-04）。
  [H] Part V MS-3（K=3、中心インパルスの伝播）：既存の記録は小数 6 桁の固定表示なので、
      「τ=1 で d=1,2,3 は 0.000000」が厳密な 0 か、表示の桁より小さいだけかを指数表示で見る。
      E_bg(d)/E_bg(3) − 1 と、真空（ε=0）との差の両方を出す。
実行: /usr/bin/python3 03_check_Part4to8_claude_v0c.py
出力: 03_check_Part4to8_claude_v0c.txt
"""
import os
import sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
PAPER = os.path.normpath(os.path.join(HERE, "..", "..", "三次元正方配列の積と自己無撞着_20261127"))
sys.path.insert(0, PAPER)

from bm_product_algebra_tables_v0 import make_mult_table  # noqa: E402
from tri_loop_large_crystal_v0 import tri_prod_fast, tensor_prod_3d  # noqa: E402
from tri_loop_part5_multishell_gravity_v0 import (  # noqa: E402
    build_closure, build_structure_tensor, step_tri_K, extract_shell_bg_profile)

lines = []


def log(s=""):
    print(s, flush=True)
    lines.append(s)


def main():
    O8 = np.array(make_mult_table(8), dtype=np.float64)
    D0 = np.zeros((8, 8, 8)); D0[0, 0, 0] = 1.0
    U = tensor_prod_3d(O8, O8)
    U[0, 1, 0] += 1e-4
    U /= np.linalg.norm(U)
    with np.errstate(all="ignore"):
        for _ in range(200):
            P = tri_prod_fast(U)
            U = P / np.linalg.norm(P)
    H_mat = U.reshape(8, 8, 8, 8, 8, 8).transpose(0, 2, 4, 1, 3, 5).reshape(512, 512)
    _, _, vt = np.linalg.svd(H_mat, full_matrices=False)
    M8 = vt[0].reshape(8, 8, 8)
    Mp = np.zeros((8, 8, 8))
    for a in [4, 5]:
        for b in [2, 3]:
            for c in [4, 5]:
                Mp[a, b, c] = M8[a, b - 2, c]
    b_out = build_closure([O8, D0], max_dim=16)
    b_in = build_closure([M8, Mp], max_dim=16)
    G_out = build_structure_tensor(b_out)
    G_in = build_structure_tensor(b_in)
    cO = np.array([float(np.sum(O8 * b)) for b in b_out]); cO /= np.linalg.norm(cO)
    cD = np.array([float(np.sum(D0 * b)) for b in b_out]); cD /= np.linalg.norm(cD)
    cM = np.array([float(np.sum(M8 * b)) for b in b_in]); cM /= np.linalg.norm(cM)
    cP = np.array([float(np.sum(Mp * b)) for b in b_in]); cP /= np.linalg.norm(cP)

    def init(K, eps):
        bg = cO; pr = cD
        for _ in range(K - 1):
            bg = np.tensordot(bg, cO, axes=0)
            pr = np.tensordot(pr, cD, axes=0)
        C = np.tensordot(bg, cM, axes=0) + eps * np.tensordot(pr, cP, axes=0)
        return C / np.linalg.norm(C)

    K = 3
    eps = 0.6 * 0.001997
    log("[H] Part V MS-3：K=3、ε=0.6 ε_c(3)。Δφ(d)=½ln(E_bg(d)/E_bg(3)) を指数表示で")
    log("    あわせて、真空 (ε=0) の同じ歩での E_bg(d) との相対差 E_p(d)/E_v(d) − 1 を出す")
    Cp = init(K, eps)
    Cv = init(K, 0.0)
    for st in range(0, 6):
        if st > 0:
            Cp, _ = step_tri_K(Cp, G_out, G_in, K)
            Cv, _ = step_tri_K(Cv, G_out, G_in, K)
        Ep, _ = extract_shell_bg_profile(Cp, b_out, b_in, K)
        Ev, _ = extract_shell_bg_profile(Cv, b_out, b_in, K)
        dphi = [0.5 * float(np.log(Ep[d] / Ep[K])) for d in range(K + 1)]
        rel = [Ep[d] / Ev[d] - 1.0 for d in range(K + 1)]
        log(f"  τ={st}: Δφ(d)=" + ", ".join(f"{x:+.3e}" for x in dphi) + " | E_p/E_v−1=" + ", ".join(f"{x:+.3e}" for x in rel))

    with open(os.path.join(HERE, "03_check_Part4to8_claude_v0c.txt"), "w", encoding="utf-8") as f:
        f.write("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
