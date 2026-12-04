#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
影響分析 03（Part IV〜VIII）の軽い確認・追加分（Claude Code、2026-12-04）。
03_check_Part4to8_claude_v0.py の [A] で、背景 H(τ=200) の「時計の位相」が丸めの入り方で変わることが分かった。
ここでは Part V の多殻計算（閉包エンジン）が、その位相にどれだけ依存するかを見る。

  [G1] MS-6（スピン 2 源、K=2）：Δθ(0)、Δθ(1)、E(0)/E(2) を、方法 A・B・D の M8 で比べる
  [G2] MS-2（スカラー源、K=2・K=3、弱結合）：Δφ(d) を、方法 A・B・D の M8 と、止める歩数 τ で比べる

実行: /usr/bin/python3 03_check_Part4to8_claude_v0b.py
出力: 03_check_Part4to8_claude_v0b.txt
"""
import os
import sys
import time
import math
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
PAPER = os.path.normpath(os.path.join(HERE, "..", "..", "三次元正方配列の積と自己無撞着_20261127"))
sys.path.insert(0, PAPER)

from bm_product_algebra_tables_v0 import make_mult_table  # noqa: E402
from tri_loop_large_crystal_v0 import tri_prod_fast, tensor_prod_3d  # noqa: E402
from tri_loop_part5_multishell_gravity_v0 import (  # noqa: E402
    build_closure, build_structure_tensor, step_tri_K, extract_shell_bg_profile)
from tri_loop_part5_spin2_g00_v0 import step_tri_K_gen, extract_bg_vecs  # noqa: E402

lines = []


def log(s=""):
    print(s, flush=True)
    lines.append(s)


def m8_of(H):
    H_mat = H.reshape(8, 8, 8, 8, 8, 8).transpose(0, 2, 4, 1, 3, 5).reshape(512, 512)
    _, s, vt = np.linalg.svd(H_mat, full_matrices=False)
    return vt[0].reshape(8, 8, 8)


def main():
    t0 = time.time()
    O8 = np.array(make_mult_table(8), dtype=np.float64)
    D0 = np.zeros((8, 8, 8)); D0[0, 0, 0] = 1.0
    seed = tensor_prod_3d(O8, O8)
    seed[0, 1, 0] += 1e-4
    UA = seed / np.linalg.norm(seed)
    UB = seed.copy()
    UD = seed.copy()
    with np.errstate(all="ignore"):
        for _ in range(200):
            PA = tri_prod_fast(UA); UA = PA / np.linalg.norm(PA)
            PB = tri_prod_fast(UB); UB = np.ldexp(PB, -math.frexp(float(np.max(np.abs(PB))))[1])
            PD = tri_prod_fast(UD); UD = PD / np.linalg.norm(PD)
    M8s = {"A": m8_of(UA), "B": m8_of(UB / np.linalg.norm(UB)), "D": m8_of(UD)}

    b_out = build_closure([O8, D0], max_dim=16)
    G_out = build_structure_tensor(b_out)
    c_O8 = np.array([float(np.sum(O8 * b)) for b in b_out]); c_O8 /= np.linalg.norm(c_O8)
    c_D0 = np.array([float(np.sum(D0 * b)) for b in b_out]); c_D0 /= np.linalg.norm(c_D0)

    log("=" * 90)
    log("[G1] Part V MS-6（スピン 2 源、K=2、τ=40）：背景の位相（方法 A・B・D の M8）への依存")
    log("=" * 90)
    Msx = np.zeros((8, 8, 8))
    for a in [4, 5]:
        for b in [2, 3]:
            for c in [4, 5]:
                if a != c:
                    Msx[a, b, c] = 1.0
    Msx /= np.linalg.norm(Msx)
    for name, M8 in M8s.items():
        b_in = build_closure([M8, Msx], max_dim=20)
        G_in = build_structure_tensor(b_in)
        c_M8 = np.array([float(np.sum(M8 * b)) for b in b_in]); c_M8 /= np.linalg.norm(c_M8)
        c_Msx = np.array([float(np.sum(Msx * b)) for b in b_in]); c_Msx /= np.linalg.norm(c_Msx)
        for eps in [0.002, 0.005, 0.008]:
            bg = np.tensordot(c_O8, c_O8, axes=0)
            pr = np.tensordot(c_D0, c_D0, axes=0)
            C = np.tensordot(bg, c_M8, axes=0) + eps * np.tensordot(pr, c_Msx, axes=0)
            C /= np.linalg.norm(C)
            out = []
            for st in range(1, 81):
                C, nP = step_tri_K_gen(C, G_out, G_in, 2)
                if st in (20, 40, 80):
                    _, Ed, thd = extract_bg_vecs(C, b_out, b_in, 2)
                    d0 = (thd[0] - thd[2] + np.pi) % (2 * np.pi) - np.pi
                    d1 = (thd[1] - thd[2] + np.pi) % (2 * np.pi) - np.pi
                    out.append(f"τ={st}: Δθ(0)={d0:+.4e} Δθ(1)={d1:+.4e} E0/E2={Ed[0]/Ed[2]:.4f} ||P||={nP:.6f}")
            log(f"  M8({name}) 内側閉包 {len(b_in)}D ε_sx={eps:.3f} | " + " | ".join(out))

    log("\n" + "=" * 90)
    log("[G2] Part V MS-2（スカラー源、弱結合）：Δφ(d) の、背景の位相と τ への依存")
    log("=" * 90)
    for K, eps in [(2, 0.6 * 0.0134735), (3, 0.6 * 0.001997)]:
        for name, M8 in M8s.items():
            Mp = np.zeros((8, 8, 8))
            for a in [4, 5]:
                for b in [2, 3]:
                    for c in [4, 5]:
                        Mp[a, b, c] = M8[a, b - 2, c]
            b_in = build_closure([M8, Mp], max_dim=16)
            G_in = build_structure_tensor(b_in)
            c_M8 = np.array([float(np.sum(M8 * b)) for b in b_in]); c_M8 /= np.linalg.norm(c_M8)
            c_Mp = np.array([float(np.sum(Mp * b)) for b in b_in]); c_Mp /= np.linalg.norm(c_Mp)
            bg = c_O8; pr = c_D0
            for _ in range(K - 1):
                bg = np.tensordot(bg, c_O8, axes=0)
                pr = np.tensordot(pr, c_D0, axes=0)
            C = np.tensordot(bg, c_M8, axes=0) + eps * np.tensordot(pr, c_Mp, axes=0)
            C /= np.linalg.norm(C)
            log(f"  K={K} M8({name}) 内側閉包 {len(b_in)}D ε={eps:.6e}")
            for st in range(1, 81):
                C, nP = step_tri_K(C, G_out, G_in, K)
                if st in (10, 20, 30, 40, 60, 80):
                    Ed, thd = extract_shell_bg_profile(C, b_out, b_in, K)
                    dphi = [0.5 * math.log(Ed[d] / Ed[K]) for d in range(K + 1)]
                    dth = [(thd[d] - thd[K] + np.pi) % (2 * np.pi) - np.pi for d in range(K + 1)]
                    log(f"    τ={st:2d} ||P||={nP:.6f} Δφ(d)=" + ", ".join(f"{x:+.5e}" for x in dphi)
                        + " | Δθ(d)=" + ", ".join(f"{x:+.2e}" for x in dth))

    log(f"\nDone in {time.time() - t0:.1f}s.")
    with open(os.path.join(HERE, "03_check_Part4to8_claude_v0b.txt"), "w", encoding="utf-8") as f:
        f.write("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
