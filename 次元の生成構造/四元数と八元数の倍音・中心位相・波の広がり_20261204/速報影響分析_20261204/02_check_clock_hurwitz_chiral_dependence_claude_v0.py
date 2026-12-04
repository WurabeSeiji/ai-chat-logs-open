#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
影響分析 02 のための軽い確認（その 3）。Claude Code、2026-12-04。

背景 H の位相（時間結晶の回転の位置）は、計算のしかたとプローブを入れる時刻で変わる。
ここでは、次の読出しが H の取り方で変わるかを見る。乱数は使わない。倍精度。既存ファイルは変更しない。

  a. 第 5 速報の時計の量: 基準 phi_0（τ=20..40 の平均）、σ_x プローブの phi_b23/phi_0 と d1_b23、
     P4 の phi_P(0)/phi_0
  b. 第 6 速報の Hurwitz 4 段階（ε=0.05、30 歩）: nz、衣／芯比、芯の占有率、倍音の割合
  c. 第 7 速報のカイラル分裂（ε=0.10）: 28, 29, 30 歩目の ||P||（同カイラルと逆カイラル）

H の取り方: 計算 A（既存と同じ）の τ=200、τ=201、計算 B（足し算の順番を変えたもの）の τ=200。
既存のスクリプトと同じ式を、内側の添字だけ一般化して使う。

実行: /usr/bin/python3 02_check_clock_hurwitz_chiral_dependence_claude_v0.py
出力: 02_check_clock_hurwitz_chiral_dependence_claude_v0.txt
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

OUT_PATH = os.path.join(HERE, "02_check_clock_hurwitz_chiral_dependence_claude_v0.txt")
lines = []


def out(s=""):
    print(s, flush=True)
    lines.append(s)


def tri_prod_alt(T):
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


def walsh(n=8):
    H = np.array([[1.0]])
    while H.shape[0] < n:
        H = np.block([[H, H], [H, -H]])
    H /= np.sqrt(n)
    return H, np.array([bin(i).count("1") for i in range(n)])


def build_probe(O_part, M8, pair, bbg, bpr, mode="M8"):
    P = np.zeros((64, 64, 64))
    for A in range(8):
        for B in range(8):
            for C in range(8):
                val = O_part[A, B, C]
                if val == 0.0:
                    continue
                for a in pair:
                    for kb in range(2):
                        for c in pair:
                            if mode == "M8":
                                m = M8[a, bbg[kb], c]
                            elif mode == "M8T":
                                m = M8[c, bbg[kb], a]
                            else:  # sigma_x
                                m = 1.0 if a != c else 0.0
                            P[A * 8 + a, B * 8 + bpr[kb], C * 8 + c] += val * m
    return P / np.linalg.norm(P)


def site_phi_d1(Up, Uc, bsel):
    Tp = six(Up)[:, :, :, :, bsel, :]
    Tc = six(Uc)[:, :, :, :, bsel, :]
    E, d1, phi = np.zeros(8), np.zeros(8), np.zeros(8)
    for A in range(8):
        vp, vc = Tp[A].ravel(), Tc[A].ravel()
        a, b = float(np.linalg.norm(vp)), float(np.linalg.norm(vc))
        E[A] = b * b
        if a > 1e-14 and b > 1e-14:
            d1[A] = float(np.linalg.norm(vc / b - vp / a))
            phi[A] = float(np.arccos(abs(float(np.clip(np.dot(vp, vc) / (a * b), -1, 1)))))
    return E, d1, phi


def main():
    t0 = time.time()
    O8 = np.array(make_mult_table(8), dtype=np.float64)
    H4 = np.array(make_mult_table(4), dtype=np.float64)
    C2 = np.array(make_mult_table(2), dtype=np.float64)
    W8, orders = walsh(8)
    out("=" * 78)
    out("影響分析 02 の確認（その 3）：時計の量・Hurwitz の比・カイラル分裂は H の取り方で変わるか")
    out("=" * 78)
    out("既存の記録の値: phi_0 = 1.098754; σ_x: phi_b23/phi_0 = 0.65778, d1_b23 = 0.7071;")
    out("  Hurwitz(ε=0.05) 衣／芯 = 0, 1.00000, 2.98804, 6.68202; カイラル ||P|| = 0.046873 / 0.046212")

    cases = []
    for cname, tri, taus in (("計算 A（既存と同じ）", tri_prod_fast, (200, 201)), ("計算 B（足し算の順番を変更）", tri_prod_alt, (200,))):
        U = tensor_prod_3d(O8, O8).copy()
        U[0, 1, 0] += 1e-4
        U /= np.linalg.norm(U)
        for tau in range(1, max(taus) + 1):
            U, _ = step(tri, U)
            if tau in taus:
                cases.append((cname, tri, tau, U.copy()))

    for cname, tri, tau, H in cases:
        sup = inner_support(H)
        pair, bbg = sup[0], sup[1]
        bpr = [p for p in ([2, 3], [4, 5], [6, 7]) if p != pair][0]
        _, _, vt = np.linalg.svd(six(H).reshape(512, 512), full_matrices=False)
        M8 = vt[0].reshape(8, 8, 8)
        out()
        out("-" * 78)
        out(f"[{cname}、H を τ={tau} で取る] 内側の支持 a,c={pair}, 背景 b={bbg}, 粒子 b={bpr}")
        out("-" * 78)

        # a. 時計
        Uh = H.copy()
        ref = []
        for st in range(1, 41):
            Un, _ = step(tri, Uh)
            if st >= 20:
                _, _, ph = site_phi_d1(Uh, Un, bbg)
                ref.append(float(np.mean(ph)))
            Uh = Un
        phi0 = float(np.mean(ref))
        out(f"  a. 基準 phi_0（τ=20..40 平均）= {phi0:.6f}; その間の 1 歩ごとの値の最小・最大 = {min(ref):.4f}, {max(ref):.4f}")
        O_d0 = np.zeros((8, 8, 8))
        O_d0[0, 0, 0] = 1.0
        probes_a = [
            ("σ_x (ε=0.05)", 0.05, build_probe(O8, M8, pair, bbg, bpr, "sx")),
            ("σ_x (ε=0.20)", 0.20, build_probe(O8, M8, pair, bbg, bpr, "sx")),
            ("P4  (ε=0.16)", 0.16, build_probe(O_d0, M8, pair, bbg, bpr, "M8")),
        ]
        for nm, eps, P in probes_a:
            Ut = H + eps * P
            Ut /= np.linalg.norm(Ut)
            pb, pp, dd, pp0 = [], [], [], []
            for st in range(1, 41):
                Un, _ = step(tri, Ut)
                if st >= 20:
                    _, _, phb = site_phi_d1(Ut, Un, bbg)
                    _, d1p, php = site_phi_d1(Ut, Un, bpr)
                    pb.append(float(np.mean(phb)))
                    pp.append(float(np.mean(php)))
                    pp0.append(float(php[0]))
                    dd.append(float(np.mean(d1p)))
                Ut = Un
            out(
                f"     {nm}: phi_bg/phi_0 = {np.mean(pb)/phi0:.5f}, phi_b23/phi_0 = {np.mean(pp)/phi0:.5f}, "
                f"phi_P(0)/phi_0 = {np.mean(pp0)/phi0:.5f}, d1_b23 = {np.mean(dd):.4f}, phi_b23 そのもの = {np.mean(pp):.6f} rad"
            )

        # b. Hurwitz
        for nm, tab, d in (("O8", O8, 8), ("H4", H4, 4), ("C2", C2, 2), ("R1", np.ones((1, 1, 1)), 1)):
            O_sub = np.zeros((8, 8, 8))
            O_sub[:d, :d, :d] = tab
            P = build_probe(O_sub, M8, pair, bbg, bpr, "M8")
            Ut = H + 0.05 * P
            Ut /= np.linalg.norm(Ut)
            for _ in range(30):
                Ut, _ = step(tri, Ut)
            a = np.abs(Ut)
            Tpr = six(Ut)[:, :, :, :, bpr, :]
            e_tot = float(np.sum(Tpr ** 2))
            e_core = float(np.sum(Tpr[:d, :d, :d] ** 2))
            p_x = (np.sum(Tpr ** 2, axis=(1, 2, 3, 4, 5)) + np.sum(Tpr ** 2, axis=(0, 2, 3, 4, 5)) + np.sum(Tpr ** 2, axis=(0, 1, 3, 4, 5))) / (3.0 * e_tot)
            wE = W8 @ p_x
            pE = wE ** 2 / np.sum(wE ** 2)
            byk = [float(np.sum(pE[orders == k])) for k in range(4)]
            out(
                f"  b. {nm}: nz(>1e-12) = {int(np.sum(a > 1e-12))}, 厳密に 0 でない数 = {int(np.count_nonzero(a))}, E_tot = {e_tot:.6f}, "
                f"衣／芯 = {(e_tot - e_core)/e_core:.5f}, 芯／全 = {e_core/e_tot:.5f}, 倍音 k0:k1:k2:k3 = "
                + ":".join(f"{x:.6f}" for x in byk)
            )

        # c. カイラル
        for nm, mode in (("O8⊗M8  ", "M8"), ("O8⊗M8^T", "M8T")):
            P = build_probe(O8, M8, pair, bbg, bpr, mode)
            Ut = H + 0.10 * P
            Ut /= np.linalg.norm(Ut)
            ns = []
            for st in range(1, 31):
                Ut, nP = step(tri, Ut)
                ns.append(nP)
            out(f"  c. {nm}: ||P|| の 26〜30 歩目 = " + ", ".join(f"{x:.6f}" for x in ns[25:30]) + f"; 1〜30 歩目の最小・最大 = {min(ns):.6f}, {max(ns):.6f}")

    out(f"\n所要 {time.time() - t0:.1f} 秒")
    with open(OUT_PATH, "w", encoding="utf-8") as f:
        f.write("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
