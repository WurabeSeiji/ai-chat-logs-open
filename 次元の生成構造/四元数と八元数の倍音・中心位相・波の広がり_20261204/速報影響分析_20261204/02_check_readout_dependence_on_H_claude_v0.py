#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
影響分析 02 のための軽い確認（その 2）。Claude Code、2026-12-04。

02_check_H_inner_pair_selection_claude_v0.py で、背景 H の内側の対は丸めで決まり、
時間結晶の位相も計算のしかたで変わることが分かった。ここでは、H から読んだ量（第 5 速報の代表値）が、
  (i)  プローブを入れる時刻（H を τ=200 でなく 201, 202, 205 で取る。位相が違う）
  (ii) 足し算の順番を変えた計算（別の対が残った H）
で変わるかどうかを見る。乱数は使わない。倍精度のまま。既存ファイルは変更しない。

読む量:
  a. 第 5 速報 表 1 の 4 クラスのエネルギー比（P4、ε=0.16、40 歩後）
     既存の解剖スクリプトと同じ読み方（b=背景の 1 本目だけ、2×2 ブロックの c0, cJ から r²）と、
     位相によらない読み方（背景の b 2 本・内側の全成分の二乗和）の両方。
  b. 第 5 速報 表 3 の臨界崩壊（ε=0.270 と 0.275、60 歩後の nz と ||P||）

実行: /usr/bin/python3 02_check_readout_dependence_on_H_claude_v0.py
出力: 02_check_readout_dependence_on_H_claude_v0.txt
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

OUT_PATH = os.path.join(HERE, "02_check_readout_dependence_on_H_claude_v0.txt")
lines = []


def out(s=""):
    print(s, flush=True)
    lines.append(s)


def tri_prod_alt(T):
    """数式は tri_prod_fast と同じ。足し算の順番だけが違う（その 1 のスクリプトと同じもの）。"""
    N = T.shape[0]
    Y = (T.reshape(N * N, N) @ T.reshape(N, N * N)).reshape(N, N, N, N)
    Y_pqjk = np.ascontiguousarray(Y.transpose(2, 0, 1, 3)).reshape(N * N, N * N)
    return (T.reshape(N, N * N) @ Y_pqjk).reshape(N, N, N)


def step(tri, U):
    P = tri(U)
    n = float(np.linalg.norm(P))
    return P / n, n


def six(U):
    return U.reshape(8, 8, 8, 8, 8, 8).transpose(0, 2, 4, 1, 3, 5)  # [A,B,C,a,b,c]


def inner_support(U):
    T6 = np.abs(six(U))
    return [sorted(int(x) for x in np.where(T6.sum(axis=tuple(y for y in range(6) if y != ax)) > 0)[0]) for ax in (3, 4, 5)]


def make_P4(H, pair, bbg, bpr, site=0):
    """既存スクリプトと同じ作り方。M8 は H の SVD の第 1 右特異ベクトル。添字だけ一般化。"""
    H_mat = six(H).reshape(512, 512)
    _, _, vt = np.linalg.svd(H_mat, full_matrices=False)
    M8 = vt[0].reshape(8, 8, 8)
    P = np.zeros((64, 64, 64))
    for a in pair:
        for kb in range(2):
            for c in pair:
                P[site * 8 + a, 0 * 8 + bpr[kb], site * 8 + c] = M8[a, bbg[kb], c]
    return P / np.linalg.norm(P)


def metric_classes(U, O8, pair, bbg):
    T6 = six(U)

    def r2_block(A, B, C):
        Bk = T6[A, B, C][np.ix_(pair, [bbg[0]], pair)][:, 0, :]
        c0 = 0.5 * (Bk[0, 0] + Bk[1, 1])
        cJ = 0.5 * (Bk[1, 0] - Bk[0, 1])
        return float(c0 * c0 + cJ * cJ)

    def e_full(A, B, C):
        return float(np.sum(T6[A, B, C][:, bbg, :] ** 2))

    res = {}
    for nm, f in (("既存の読み方", r2_block), ("位相によらない読み方", e_full)):
        ref = f(1, 0, 1)
        cls = {"中心 (0,0,0)": [], "動径 (0,m,m),(m,m,0)": [], "接線 (m,n,p)": [], "遠方自己 (m,0,m)": []}
        for A in range(8):
            for B in range(8):
                for C in range(8):
                    if abs(O8[A, B, C]) < 0.5:
                        continue
                    v = f(A, B, C) / ref
                    if A == 0 and B == 0:
                        cls["中心 (0,0,0)"].append(v)
                    elif (A == 0 and B == C) or (C == 0 and A == B):
                        cls["動径 (0,m,m),(m,m,0)"].append(v)
                    elif B == 0 and A == C:
                        cls["遠方自己 (m,0,m)"].append(v)
                    else:
                        cls["接線 (m,n,p)"].append(v)
        res[nm] = {k: (len(v), float(np.mean(v)), float(np.max(v) - np.min(v))) for k, v in cls.items()}
    return res


def main():
    t0 = time.time()
    O8 = np.array(make_mult_table(8), dtype=np.float64)
    out("=" * 78)
    out("影響分析 02 の確認（その 2）：H から読んだ量は、H の位相・残った対で変わるか")
    out("=" * 78)

    cases = []
    for cname, tri in (("計算 A（既存と同じ）", tri_prod_fast), ("計算 B（足し算の順番を変更）", tri_prod_alt)):
        U = tensor_prod_3d(O8, O8).copy()
        U[0, 1, 0] += 1e-4
        U /= np.linalg.norm(U)
        keep = {}
        for tau in range(1, 206):
            U, _ = step(tri, U)
            if tau in (200, 201, 202, 205):
                keep[tau] = U.copy()
        for tau in (200, 201, 202, 205) if tri is tri_prod_fast else (200,):
            cases.append((cname, tri, tau, keep[tau]))

    for cname, tri, tau, H in cases:
        sup = inner_support(H)
        pair = sup[0]
        bbg = sup[1]
        others = [p for p in ([2, 3], [4, 5], [6, 7]) if p != pair]
        out()
        out("-" * 78)
        out(f"[{cname}、H を τ={tau} で取る]  内側の支持: a={sup[0]}, b={sup[1]}, c={sup[2]}")
        out("-" * 78)
        for bpr in others:
            P4 = make_P4(H, pair, bbg, bpr)
            out(f"  粒子の b チャネル = {bpr}")
            # a. 4 クラス（ε=0.16、40 歩）
            Ut = H + 0.16 * P4
            Ut /= np.linalg.norm(Ut)
            for _ in range(40):
                Ut, _ = step(tri, Ut)
            mc = metric_classes(Ut, O8, pair, bbg)
            for nm, d in mc.items():
                s = "; ".join(f"{k}: {v[1]:.7f}（{v[0]} 本、幅 {v[2]:.1e}）" for k, v in d.items())
                out(f"    a. 4 クラス [{nm}] {s}")
            # b. 臨界崩壊（60 歩）
            for eps in (0.270, 0.275):
                Ut = H + eps * P4
                Ut /= np.linalg.norm(Ut)
                nP = 0.0
                for _ in range(60):
                    Ut, nP = step(tri, Ut)
                a = np.abs(Ut)
                out(f"    b. ε={eps:.3f}、60 歩後: nz(>1e-12)={int(np.sum(a > 1e-12))}, 厳密に 0 でない数={int(np.count_nonzero(a))}, ||P||={nP:.5f}")
            if tri is tri_prod_fast and tau != 200:
                break  # 時刻を変えた場合は、既存と同じ b チャネル（最初の 1 つ）だけ

    out(f"\n所要 {time.time() - t0:.1f} 秒")
    with open(OUT_PATH, "w", encoding="utf-8") as f:
        f.write("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
