#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
影響分析 02（第 5〜第 7 速報、Part 2、Part 3）のための軽い確認。Claude Code、2026-12-04。

第 5〜第 7 速報と Part 3 のスクリプトは、すべて同じ手順で背景 H を作っている。
    T0 = O8 ⊗ O8,  T0[0,1,0] += 1e-4,  ノルムで割る,  P/||P|| を 200 歩
そのあと内側の添字を a,c ∈ {4,5}、b ∈ {0,1}（背景）、b ∈ {2,3}（粒子）と決め打ちして読んでいる。

ここで確かめること（乱数は使わない。倍精度のまま。既存ファイルは変更しない）:
  1. 初期値を変えない内側の自己同型（e0, e1 を動かさない符号つき入れ替え、96 個）に対して、
     倍精度の軌道がどれだけ不変でなくなるか（N=8 対照実験の 6.2 と同じ量を N=64 で測る）。
  2. H で 0 でない成分が、内側のどの添字の対に残っているか。
  3. Tri の足し算の順番だけを変えた計算（数式としては同じ）で、同じ対が残るか。

実行: /usr/bin/python3 02_check_H_inner_pair_selection_claude_v0.py
出力: 02_check_H_inner_pair_selection_claude_v0.txt（このスクリプトと同じフォルダ）
"""
import itertools
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
TRI_DIR = os.path.join(os.path.dirname(os.path.dirname(HERE)), "三次元正方配列の積と自己無撞着_20261127")
sys.path.insert(0, TRI_DIR)
from bm_product_algebra_tables_v0 import make_mult_table  # noqa: E402
from tri_loop_large_crystal_v0 import tri_prod_fast, tensor_prod_3d  # noqa: E402

OUT_PATH = os.path.join(HERE, "02_check_H_inner_pair_selection_claude_v0.txt")
lines = []


def out(s=""):
    print(s, flush=True)
    lines.append(s)


def tri_prod_alt(T):
    """数式は tri_prod_fast と同じ。先に q でなく r について和をとる（丸めの入り方だけが変わる）。
    Y[q,j,p,k] = Σ_r T[q,j,r] T[r,p,k],  R[i,j,k] = Σ_{p,q} T[i,p,q] Y[q,j,p,k]
    """
    N = T.shape[0]
    Y = (T.reshape(N * N, N) @ T.reshape(N, N * N)).reshape(N, N, N, N)      # [q,j,p,k]
    Y_pqjk = np.ascontiguousarray(Y.transpose(2, 0, 1, 3)).reshape(N * N, N * N)  # [(p,q),(j,k)]
    R = (T.reshape(N, N * N) @ Y_pqjk).reshape(N, N, N)
    return R


def find_inner_autos():
    """e0, e1 を動かさない、八元数の符号つき入れ替えの自己同型を全部探す（整数で厳密に判定）。"""
    O8 = np.array(make_mult_table(8), dtype=np.int64)
    autos = []
    for p in itertools.permutations(range(2, 8)):
        perm = (0, 1) + p
        for sg in itertools.product((1, -1), repeat=6):
            sign = (1, 1) + sg
            R = np.zeros_like(O8)
            s = np.array(sign)
            pm = np.array(perm)
            R[np.ix_(pm, pm, pm)] = O8 * s[:, None, None] * s[None, :, None] * s[None, None, :]
            if np.array_equal(R, O8):
                autos.append((pm, s.astype(np.float64)))
    return autos


def act_inner(U, pm, s):
    """64 添字 = 外側 A × 内側 a。内側の 3 つの添字に e_a -> s[a] e_pm[a] を施す。"""
    T6 = U.reshape(8, 8, 8, 8, 8, 8)  # [A,a,B,b,C,c]
    W = T6 * s[None, :, None, None, None, None] * s[None, None, None, :, None, None] * s[None, None, None, None, None, :]
    R = np.zeros_like(T6)
    idx = np.arange(8)
    R[np.ix_(idx, pm, idx, pm, idx, pm)] = W
    return R.reshape(64, 64, 64)


def pair_energy(U):
    """内側の第 1・第 2・第 3 添字それぞれについて、対 {0,1},{2,3},{4,5},{6,7} が持つ二乗和の割合。"""
    T6 = U.reshape(8, 8, 8, 8, 8, 8) ** 2
    tot = float(T6.sum())
    res = []
    for ax in (1, 3, 5):
        other = tuple(x for x in range(6) if x != ax)
        e = T6.sum(axis=other) / tot
        res.append([float(e[0] + e[1]), float(e[2] + e[3]), float(e[4] + e[5]), float(e[6] + e[7])])
    return res


def run_one(name, tri, autos, O8):
    out("-" * 78)
    out(f"[{name}]")
    out("-" * 78)
    U = tensor_prod_3d(O8, O8).copy()
    U[0, 1, 0] += 1e-4
    U /= np.linalg.norm(U)
    report = {0, 1, 2, 3, 5, 10, 20, 30, 40, 50, 60, 70, 80, 90, 100, 120, 150, 200}
    out(f"{'tau':>4s} | {'対称性の破れ':>12s} | {'厳密に0でない数':>8s} {'>1e-12':>7s} {'最小の|成分|':>12s} | 内側の第1添字の対 {{0,1}},{{2,3}},{{4,5}},{{6,7}} の割合 ／ 第2添字")
    for tau in range(0, 201):
        if tau in report:
            nrmU = float(np.linalg.norm(U))
            brk = 0.0
            for pm, s in autos:
                brk = max(brk, float(np.linalg.norm(act_inner(U, pm, s) - U)) / nrmU)
            a = np.abs(U)
            nz_exact = int(np.count_nonzero(a))
            nz_thr = int(np.sum(a > 1e-12))
            min_nz = float(a[a > 0].min())
            pe = pair_energy(U)
            out(
                f"{tau:4d} | {brk:12.3e} | {nz_exact:8d} {nz_thr:7d} {min_nz:12.3e} | "
                + " ".join(f"{x:.6f}" for x in pe[0]) + " ／ " + " ".join(f"{x:.6f}" for x in pe[1])
            )
        if tau < 200:
            P = tri(U)
            U = P / float(np.linalg.norm(P))
    # H の内側の支持
    T6 = np.abs(U.reshape(8, 8, 8, 8, 8, 8))
    sup = [sorted(int(x) for x in np.where(T6.sum(axis=tuple(y for y in range(6) if y != ax)) > 0)[0]) for ax in (1, 3, 5)]
    out(f"  H(τ=200) の内側の支持（厳密に 0 でない添字）: 第1添字 a = {sup[0]}, 第2添字 b = {sup[1]}, 第3添字 c = {sup[2]}")
    return U


def main():
    t0 = time.time()
    O8 = np.array(make_mult_table(8), dtype=np.float64)
    autos = find_inner_autos()
    out("=" * 78)
    out("影響分析 02 の確認：背景 H（N=64、200 歩）で内側のどの対が残るかは丸めで決まるか")
    out("=" * 78)
    out(f"e0, e1 を動かさない内側の自己同型（符号つき入れ替え）の個数 = {len(autos)}")
    U0 = tensor_prod_3d(O8, O8).copy()
    U0[0, 1, 0] += 1e-4
    brk0 = max(float(np.abs(act_inner(U0, pm, s) - U0).max()) for pm, s in autos)
    out(f"初期値（O8⊗O8 の (0,1,0) に +1e-4）は、この {len(autos)} 個すべてで不変か: 最大の差 = {brk0:.3e}")
    out("（差が 0 なら、厳密な計算では軌道全体がこの入れ替えで不変で、対 (2,3),(4,5),(6,7) は等しいまま）")
    out()
    HA = run_one("計算 A：既存スクリプトと同じ tri_prod_fast", tri_prod_fast, autos, O8)
    out()
    HB = run_one("計算 B：足し算の順番だけを変えた Tri（数式は同じ）", tri_prod_alt, autos, O8)
    out()
    # 1 歩での A と B の差（数式が同じであることの確認）
    U = U0 / np.linalg.norm(U0)
    d1 = float(np.linalg.norm(tri_prod_fast(U) - tri_prod_alt(U)) / np.linalg.norm(tri_prod_fast(U)))
    out(f"1 歩での計算 A と計算 B の相対差 = {d1:.3e}（丸めの大きさなら数式は同じ）")
    ov = abs(float(np.vdot(HA, HB))) / (float(np.linalg.norm(HA)) * float(np.linalg.norm(HB)))
    out(f"H_A と H_B の重なり |<H_A, H_B>| = {ov:.6f}（1 なら同じ状態、0 なら直交）")
    # 自己同型で移り合うか
    best = 0.0
    for pm, s in autos:
        g = act_inner(HB, pm, s)
        best = max(best, abs(float(np.vdot(HA, g))) / (float(np.linalg.norm(HA)) * float(np.linalg.norm(g))))
    out(f"自己同型で H_B を移したときの H_A との重なりの最大 = {best:.6f}（位相がそろわなければ 1 にはならない）")
    out(f"\n所要 {time.time() - t0:.1f} 秒")
    with open(OUT_PATH, "w", encoding="utf-8") as f:
        f.write("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
