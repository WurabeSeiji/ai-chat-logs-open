#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
影響分析 02 のための軽い確認（その 4）。Claude Code、2026-12-04。

  a. 真空（プローブなし）の視野角 <ρ>_w は、読む時刻で変わるか。
     第 5 速報は τ=200 で 0.576699、Part 3 は τ=75 で 0.7767719701 と書いている。どちらもプローブなしの軌道。
     既存スクリプト（tri_loop_n64_gravity_time_lorentz_v0.py の measure_view_angle_stats）と同じ読み方で、
     τ=75, 76, 77, 100, 200, 201, 202 を読む。
  b. Part 3 の 5.1（分解能しきい値の掃引）が読んでいる τ=75 の状態で、
     厳密に 0 でない成分の数と、0 でない成分の最小の大きさ。τ=66〜80 の推移も記録する。
     （負けた側の成分が、倍精度の下限を超えて 0 になった時刻を見る）

乱数は使わない。倍精度。既存ファイルは変更しない。
実行: /usr/bin/python3 02_check_view_angle_and_underflow_claude_v0.py
出力: 02_check_view_angle_and_underflow_claude_v0.txt
"""
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
TRI_DIR = os.path.join(os.path.dirname(os.path.dirname(HERE)), "三次元正方配列の積と自己無撞着_20261127")
sys.path.insert(0, TRI_DIR)
from bm_product_algebra_tables_v0 import make_mult_table  # noqa: E402
from tri_loop_large_crystal_v0 import tri_prod_fast, tensor_prod_3d  # noqa: E402
from tri_loop_n64_gravity_time_lorentz_v0 import measure_view_angle_stats  # noqa: E402

OUT_PATH = os.path.join(HERE, "02_check_view_angle_and_underflow_claude_v0.txt")
lines = []


def out(s=""):
    print(s, flush=True)
    lines.append(s)


def main():
    t0 = time.time()
    O8 = np.array(make_mult_table(8), dtype=np.float64)
    U = tensor_prod_3d(O8, O8).copy()
    U[0, 1, 0] += 1e-4
    U /= np.linalg.norm(U)
    out("=" * 78)
    out("影響分析 02 の確認（その 4）：真空の視野角の時刻依存と、τ=75 前後の 0 の中身")
    out("=" * 78)
    out("[b] 厳密に 0 でない成分の数、|成分| > 1e-12 の数、0 でない成分の最小の大きさ")
    read_at = {75, 76, 77, 100, 200, 201, 202}
    rho_rows = []
    for tau in range(1, 203):
        P = tri_prod_fast(U)
        U = P / float(np.linalg.norm(P))
        if 60 <= tau <= 80:
            a = np.abs(U)
            out(f"  τ={tau:3d}: 厳密に 0 でない数 = {int(np.count_nonzero(a)):5d}, >1e-12 = {int(np.sum(a > 1e-12)):5d}, 最小 = {float(a[a > 0].min()):.3e}")
        if tau in read_at:
            for A in (0, 1):
                i = A * 8 + 4
                n, m, w, mn = measure_view_angle_stats(U, i, 0, i)
                rho_rows.append(f"  τ={tau:3d}, 成分 ({i},0,{i}): n_tri = {n}, 平均 ρ = {m:.6f}, <ρ>_w = {w:.10f}, 最小 ρ = {mn:.6f}")
    out()
    out("[a] 真空（プローブなし）の視野角。既存の記録: τ=200 で <ρ>_w = 0.576699、τ=75 で 0.7767719701")
    for r in rho_rows:
        out(r)
    out(f"\n所要 {time.time() - t0:.1f} 秒")
    with open(OUT_PATH, "w", encoding="utf-8") as f:
        f.write("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
