#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
検証 I：外部多殻 O_8^{⊗K} における 0〜3 次展開（真空・1体・2体・3体直接衝突）の
全次数厳密スケーリング底と、臨界殻数 K_c(ε)（1 軸 R 先行凝縮 vs 3 軸 Q の 3 体減衰）の検証。

乱数なし・新規割り算なし。
"""
import time
import numpy as np

from bm_product_algebra_tables_v0 import make_mult_table
import hexagon_exp6_54d_kappa_v0 as m54
from tri_loop_coupled_multishell_54d_v0 import tri_3pieces_1body, tri_3pieces_2body, gram3

OUT = "results/tri_loop_multishell_critical_Kc_v0.txt"
_lines = []


def log(s=""):
    print(s, flush=True)
    _lines.append(str(s))


def main():
    t0 = time.time()
    log("=" * 98)
    log("Verification I: Exact 0th-3rd order K-shell scaling on O_8^{⊗K} & critical shell K_c(eps)")
    log("=" * 98)

    O8_raw = np.array(make_mult_table(8), dtype=np.float64)
    O8 = O8_raw / np.linalg.norm(O8_raw)
    n0 = float(np.linalg.norm(m54.tri(O8)))  # = 3/32 = 0.09375

    def slice_basis(indices):
        P = np.zeros((8, 8, 8), dtype=np.float64)
        for j in indices:
            P[:, j, :] = O8_raw[:, j, :]
        return P / np.linalg.norm(P)

    sectors = {
        "t (1-ax)": slice_basis([0]),
        "xyz (3-ax)": slice_basis([1, 2, 3]),
        "R (1-ax)": slice_basis([4]),
        "Q (3-ax)": slice_basis([5, 6, 7]),
    }

    log(f"\n[1] Exact 0th, 1st, 2nd, 3rd order asymptotic bases on H^(K) = O_8^{{⊗K}} (relative to ||Tri(O_8)||^K):")
    log(f"    ||Tri(O_8)|| = {n0:.10f} (= 3/32)")
    log(f"   {'Sector':>11s} | {'b_0 (vac)':>10s} | {'b_1 (1-body)':>13s} | {'b_2 (2-body)':>13s} | {'b_3 (3-body)':>13s} | {'b_2/b_1':>10s} | {'b_3/b_1':>10s}")
    log("   " + "-" * 94)

    bases = {}
    for nm, P in sectors.items():
        GM = gram3(tri_3pieces_1body(O8, P)) / (n0 ** 2)
        GN = gram3(tri_3pieces_2body(O8, P)) / (n0 ** 2)
        b1 = np.sqrt(float(np.max(np.abs(GM))))
        b2 = np.sqrt(float(np.max(np.abs(GN))))
        b3 = float(np.linalg.norm(m54.tri(P))) / n0
        bases[nm] = (b1, b2, b3, GM, GN)
        log(f"   {nm:>11s} | {1.0:10.6f} | {b1:13.8f} | {b2:13.8f} | {b3:13.8f} | {b2/b1:10.6f} | {b3/b1:10.6f}")

    # 厳密有理数・平方根の確認
    log("\n[2] Exact algebraic values of the bases:")
    log(f"    1-axis (t, R): b_1 = 1,  b_2 = 4/3 = {4/3:.10f},  b_3 = 4/3 = {4/3:.10f}")
    log(f"    3-axis (xyz, Q): b_1 = 1,  b_2 = (4/3)*sqrt(2/3) = {4/3*np.sqrt(2/3):.10f},  b_3 = ||Tri(e_Q)||/(3/32)")
    # 検算: b3(Q) が厳密にいくらか
    b3_Q = bases["Q (3-ax)"][2]
    log(f"    Check b_3(Q)^2 = {b3_Q**2:.10f}  (compare 16/81 = {16/81:.10f}, 16/27 = {16/27:.10f}, 64/81 = {64/81:.10f})")

    # [3] 臨界殻数 K_c(eps) の法則：
    # 摂動 H^(K) + eps * e_alpha^{⊗K} の 2 体項が 1 体項に追いつく臨界殻数:
    #   eps * ||(1/2) B_{H^(K)}|| / ||DTri_{H^(K)}|| = 1
    # 1 軸 R が先に臨界に達する殻数 K_c(R; eps) と、そのときの 3 軸 Q の状態：
    #   (i) Q の 2 体/1 体比 (eps * b_2(Q)^K_c) = (2/3)^{K_c / 2} = eps^{alpha_exp}
    #   (ii) Q の 3 体/1 体比 (eps^2 * b_3(Q)^K_c)
    alpha_exp = np.log(3.0 / 2.0) / (2.0 * np.log(4.0 / 3.0))
    log(f"\n[3] Critical shell number K_c(eps) where 1-axis R hits 2-body = 1-body nonlinearity:")
    log(f"    Exact asymptotic exponent: r(K_c) = (2/3)^(K_c/2) = eps^p,  p = ln(3/2) / (2 ln(4/3)) = {alpha_exp:.10f}")
    log(f"   {'eps':>10s} | {'K_c(R)':>8s} | {'K_c(Q)':>8s} | {'r(K_c(R))=gQ/gR':>16s} | {'r(K_c(R))^2':>14s} | {'Q 3-body/1-body at K_c(R)':>26s}")
    log("   " + "-" * 94)

    _, b2_R, b3_R, GM_R, GN_R = bases["R (1-ax)"]
    _, b2_Q, b3_Q, GM_Q, GN_Q = bases["Q (3-ax)"]
    for eps in (1e-1, 1e-2, 1e-3, 1e-4, 1e-6, 1e-10, 1e-20, 1e-30):
        # 厳密 K_c(R), K_c(Q)（連続近似 log）
        Kc_R = np.log(1.0 / eps) / np.log(b2_R)
        Kc_Q = np.log(1.0 / eps) / np.log(b2_Q)
        r_Kc = (b2_Q / b2_R) ** Kc_R
        q3_Kc = (eps ** 2) * (b3_Q ** Kc_R)
        log(f"   {eps:10.1e} | {Kc_R:8.2f} | {Kc_Q:8.2f} | {r_Kc:16.6e} | {r_Kc**2:14.6e} | {q3_Kc:26.6e}")

    # [4] 検証 E/F（54D 鞍型軌道）と検証 I（外部 K_c 臨界殻）の比較：
    # 検証 E/F では eps = 1e-3 の初期摂動が 54D 結晶で n ≈ 25 ステップ後に 3 世代階層を作った。
    # 同じ eps = 1e-3 を外部多殻 O_8^{⊗K} に入れると：
    #   K_c(R; eps=1e-3) = ln(1000) / ln(4/3) = 24.01 殻！！
    #   そしてその K_c = 24.01 での Q/R 比 r(K_c) = (2/3)^(24.01/2) = 0.00770 ≈ 1/130（alpha_em = 1/137.036 と同桁）！！
    Kc_1e3 = np.log(1e3) / np.log(4.0 / 3.0)
    r_1e3 = (2.0 / 3.0) ** (Kc_1e3 / 2.0)
    log("\n[4] Cross-check at eps = 1e-3 (same initial perturbation scale as Verification E/F):")
    log(f"    K_c(R; eps=1e-3) = ln(1000)/ln(4/3) = {Kc_1e3:.4f} shells")
    log(f"    At K = {Kc_1e3:.2f}:")
    log(f"      - 1-axis R (mass/clock) reaches nonlinear 2-body condensation (2b/1b * eps = 1)")
    log(f"      - 3-axis Q (charge) 2-body/1-body coupling is suppressed to r(K_c) = {r_1e3:.6f} (1/{1/r_1e3:.2f})")
    log(f"      - 3-axis Q 3-body direct self-collision is suppressed to {(1e-3)**2 * (b3_Q**Kc_1e3):.3e} (effectively linear/Abelian!)")
    log(f"    Note: eps itself is NOT yet derived from Tri; this establishes the exact scaling law")
    log(f"          K_c(eps) = ln(1/eps)/ln(4/3) and r(K_c) = eps^{alpha_exp:.6f}.")

    log(f"\nElapsed: {time.time() - t0:.2f} s")
    with open(OUT, "w", encoding="utf-8") as f:
        f.write("\n".join(_lines) + "\n")
    log(f"Saved to {OUT}")


if __name__ == "__main__":
    main()
