#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
N=8 対照実験（tri_n8_pow2_scale_control_agy_v0）の点検。Claude Code、2026-12-04。

Antigravity の出力を一次データとして読み、次の 4 点を確かめる。乱数は使わない。

  1. E(τ)/3^τ の収束値が ½·log2(6) と何桁一致するか（報告では「30 桁一致」）。
  2. 欠陥あり（I1）で方法 A と方法 B の向きが離れる過程（d_AB の増え方）。
  3. 初期値 I1 を変えない八元数の自己同型（符号つきの添字の入れ替え）を全部探し、
     整数の厳密計算（I1 を 10^4 倍して整数にしたもの）で、割らない Tri の軌道が
     その入れ替えで厳密に不変であることを確かめる。
  4. 方法 A・方法 B の保存状態で、その不変性がどれだけ破れているか（丸めによる破れ）。

実行: /usr/bin/python3 tri_n8_pow2_scale_audit_claude_v0.py
出力: results/tri_n8_pow2_scale_audit_claude_v0.txt
"""
import itertools
import json
import os
import sys

import mpmath
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
TRI_DIR = os.path.join(os.path.dirname(HERE), "三次元正方配列の積と自己無撞着_20261127")
sys.path.insert(0, TRI_DIR)
from bm_product_algebra_tables_v0 import make_mult_table  # noqa: E402

RES = os.path.join(HERE, "results")
JSON_PATH = os.path.join(RES, "tri_n8_pow2_scale_control_agy_v0.json")
NPZ_PATH = os.path.join(RES, "tri_n8_pow2_scale_control_agy_v0_states.npz")
OUT_PATH = os.path.join(RES, "tri_n8_pow2_scale_audit_claude_v0.txt")

lines = []


def out(s=""):
    print(s, flush=True)
    lines.append(s)


def tri_int(T):
    """割らない Tri。成分は Python の整数（dtype=object）。厳密。"""
    N = T.shape[0]
    X = np.tensordot(T, T, axes=([2], [0]))          # X[i,p,j,r] = Σ_q T[i,p,q] T[q,j,r]
    R = np.empty((N, N, N), dtype=object)
    for i in range(N):
        for j in range(N):
            for k in range(N):
                s = 0
                for r in range(N):
                    for p in range(N):
                        s += X[i, p, j, r] * T[r, p, k]
                R[i, j, k] = s
    return R


def act(T, perm, sign):
    """添字の入れ替え e_a -> sign[a]·e_perm[a] を 3 つの添字すべてに施す。"""
    N = T.shape[0]
    R = np.zeros_like(T)
    for i in range(N):
        for j in range(N):
            for k in range(N):
                R[perm[i], perm[j], perm[k]] = sign[i] * sign[j] * sign[k] * T[i, j, k]
    return R


def main():
    mpmath.mp.dps = 50
    j = json.load(open(JSON_PATH, encoding="utf-8"))
    z = np.load(NPZ_PATH, allow_pickle=True)

    out("=" * 78)
    out("N=8 対照実験の点検（Claude Code）")
    out("=" * 78)

    # ---- 1. E/3^τ と ½ log2 6 ----
    out("\n[1] E(τ)/3^τ と ½·log2(6)")
    half = mpmath.log(6, 2) / 2
    out(f"  ½·log2(6)            = {mpmath.nstr(half, 32)}")
    for name in ("I0", "I1"):
        E = int(j["runs"][name]["saved_B_E_str"]["10000"]) if isinstance(j["runs"][name]["saved_B_E_str"], dict) else None
        if E is None:
            out(f"  [{name}] saved_B_E_str の形式が想定と違う")
            continue
        v = mpmath.mpf(E) / mpmath.mpf(3) ** 10000
        diff = v - half
        digits = -mpmath.log10(abs(diff) / half) if diff != 0 else mpmath.inf
        out(f"  [{name}] E(10000)/3^10000 = {mpmath.nstr(v, 32)}  差 = {mpmath.nstr(diff, 6)}  一致する桁数 ≈ {mpmath.nstr(digits, 4)}")

    # ---- 2. d_AB の増え方 ----
    out("\n[2] I1 の d_AB（方法 A と方法 B の向きの差）")
    d = j["runs"]["I1"]["d_AB"]
    prev = None
    for t in range(38, 61):
        ratio = (d[t] / prev) if prev and prev > 0 else float("nan")
        out(f"  τ={t:3d}  d_AB={d[t]:.3e}  前の歩との比={ratio:.2f}")
        prev = d[t]

    # ---- 3. 自己同型の探索と、整数の厳密計算での不変性 ----
    out("\n[3] 初期値 I1 を変えない八元数の自己同型（符号つきの入れ替え）")
    O8 = np.array(make_mult_table(8), dtype=object)
    autos = []
    for p in itertools.permutations(range(2, 8)):
        perm = (0, 1) + p
        for sg in itertools.product((1, -1), repeat=6):
            sign = (1, 1) + sg
            # 生成元 e2..e7 の像で積の表が保たれるかを全成分で確かめる
            if np.array_equal(act(O8, perm, sign), O8):
                autos.append((perm, sign))
    out(f"  e0, e1 を動かさない符号つき入れ替えの自己同型の個数 = {len(autos)}")
    for perm, sign in autos[:8]:
        out(f"    perm={perm} sign={sign}")
    # 対 (2,3),(4,5),(6,7) を動かすものがあるか
    moving = [(p, s) for p, s in autos if {p[2], p[3]} != {2, 3}]
    out(f"  そのうち対 (2,3) を別の対へ移すもの = {len(moving)}")

    out("\n  整数の厳密計算（I1 を 10^4 倍して整数化。Tri は 3 次なので軌道の向きは同じ）")
    T = O8 * 10000
    T[0, 1, 0] = T[0, 1, 0] + 1
    T = T.astype(object)
    TMAX = 6
    for tau in range(0, TMAX + 1):
        if tau > 0:
            T = tri_int(T)
        bad = sum(0 if np.array_equal(act(T, p, s), T) else 1 for p, s in autos)
        nz = int(sum(1 for v in T.flat if v != 0))
        dig = max(len(str(abs(v))) for v in T.flat)
        out(f"    τ={tau}: 0 でない成分 = {nz:3d}, 最大成分の桁数 = {dig:6d}, 不変でない自己同型の個数 = {bad} / {len(autos)}")

    # ---- 4. 保存状態での不変性の破れ ----
    out("\n[4] 保存状態での不変性の破れ（max over 自己同型 of ||g·U − U|| / ||U||）")
    taus = [0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 20, 50, 100, 200, 10000]
    for tau in taus:
        row = [f"  τ={tau:5d}"]
        for key, lab in ((f"I1_A_tau{tau}", "A"), (f"I1_B_M_tau{tau}", "B")):
            U = np.asarray(z[key], dtype=np.float64)
            nU = float(np.linalg.norm(U))
            worst = 0.0
            for p, s in autos:
                worst = max(worst, float(np.linalg.norm(act(U, p, s) - U)) / nU)
            row.append(f"{lab}: {worst:.3e}")
        out("   ".join(row))

    out("\n  最終状態で残った成分の添字（絶対値が最大成分の 1e-6 倍を超えるもの）")
    for tau in (100, 10000):
        for key, lab in ((f"I1_A_tau{tau}", "A"), (f"I1_B_M_tau{tau}", "B")):
            U = np.asarray(z[key], dtype=np.float64)
            idx = np.argwhere(np.abs(U) > 1e-6 * np.abs(U).max())
            used = sorted({int(v) for row in idx for v in row})
            out(f"    τ={tau:5d} 方法 {lab}: 成分 {len(idx)} 個、使われる添字 = {used}")

    with open(OUT_PATH, "w", encoding="utf-8") as f:
        f.write("\n".join(lines) + "\n")
    print(f"保存: {OUT_PATH}")


if __name__ == "__main__":
    main()
