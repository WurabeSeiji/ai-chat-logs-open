#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
検証 Y：微細構造定数 α ≈ 1/137.036 の 3 経路統合検証
  (1) 過去系 23/124 反射-透過式 R = cos^2(23π/124) = 0.697178, T = 1 - R = 0.302822,
      α^{-1} = 4π / T^2 = 137.036043 と、
      検証 S で見えた偶数殻物質存在上限壁 κ_wall(K) (K = 2, 4, 6; 完全 7D 閉包) の収束極限の精密対照！
      （T = 1 - κ_wall(K) として 4π/(1 - κ_wall(K))^2 が 137.036 へ向かうか 133.3 へ落ちるかを白黒判定）
  (2) ルート α-1：Part XI レプトン結合 κ_1 と α = (3/8) κ_1^2 / (4π) の精密照合
  (3) ルート α-2：GUT 裸値 (sin^2 θ_W = 3/8, α_GUT = 1/25.76 [検証 W, K=12] 等) からの
      1 ループ SM/QED 対数 RG 走行と検証 E/F のステップ数 n の照合。

乱数なし・新規割り算なし。
"""
import time
import numpy as np

from bm_product_algebra_tables_v0 import make_mult_table
import hexagon_exp6_54d_kappa_v0 as m54
import hexagon_exp10_54d_symmetry_restricted_v0 as e10
from tri_loop_o8_multishell_dynamics_v0 import sandwich_8d

OUT = "results/tri_loop_alpha_routes_and_wall_limit_v0.txt"
_lines = []


def log(s=""):
    print(s, flush=True)
    _lines.append(str(s))


def main():
    t0 = time.time()
    log("=" * 98)
    log("Verification Y: Fine-structure constant alpha (23/124 R-T wall limit, Route alpha-1, Route alpha-2)")
    log("=" * 98)

    # 基準定数 (CODATA 2022)
    alpha_inv_exp = 137.035999177
    e_exp = np.sqrt(4.0 * np.pi / alpha_inv_exp)  # 0.30282212088
    R_23_124 = np.cos(23.0 * np.pi / 124.0) ** 2
    T_23_124 = np.sin(23.0 * np.pi / 124.0) ** 2
    alpha_inv_23_124 = 4.0 * np.pi / (T_23_124 ** 2)

    log("\n[0] Reference values:")
    log(f"    CODATA:   alpha^-1 = {alpha_inv_exp:.9f},  e = sqrt(4pi*alpha) = {e_exp:.9f},  1 - e = {1 - e_exp:.9f}")
    log(f"    23/124:   R = cos^2(23pi/124) = {R_23_124:.9f},  T = 1 - R = {T_23_124:.9f},  4pi/T^2 = {alpha_inv_23_124:.9f}")

    # =========================================================================
    # [1] 偶数殻物質存在上限壁 κ_wall(K) (K = 2, 4, 6; 完全 7D 閉包) の精密計測
    #     K = 6 は 4^6 = 4,096 なので 150-300 ステップでも数秒で計算可能！
    # =========================================================================
    O8_raw = np.array(make_mult_table(8), dtype=np.float64)
    groups = [[0], [1, 2, 3], [4], [5, 6, 7]]
    E4 = []
    for g in groups:
        P = np.zeros((8, 8, 8), dtype=np.float64)
        for j in g:
            P[:, j, :] = O8_raw[:, j, :]
        E4.append(P / np.linalg.norm(P))
    M4 = np.zeros((4, 4), dtype=np.float64)
    for a in range(4):
        for b in range(4):
            M4[a, b] = float(np.vdot(sandwich_8d(E4[a], E4[b], E4[a]), E4[b]))

    # 内部 7D 完全閉包
    Bf = e10.base_f()
    Bcc = [e10.base_cd(c, c, False) for c in range(3)]
    basis = [Bf / np.linalg.norm(Bf)] + [B / np.linalg.norm(B) for B in Bcc]
    for _ in range(3):
        d_cur = len(basis)
        added = 0
        for al in range(d_cur):
            for be in range(d_cur):
                for ga in range(al, d_cur):
                    S1 = m54.sandwich(basis[al], basis[be], basis[ga])
                    S = S1 if al == ga else 0.5 * (S1 + m54.sandwich(basis[ga], basis[be], basis[al]))
                    R = S.copy()
                    for b in basis:
                        R = R - float(np.vdot(R, b)) * b
                    nR, nS = float(np.linalg.norm(R)), float(np.linalg.norm(S))
                    if nS > 1e-13 and nR / nS > 1e-10:
                        for b in basis:
                            R = R - float(np.vdot(R, b)) * b
                        basis.append(R / float(np.linalg.norm(R)))
                        added += 1
        if added == 0:
            break
    d_int = len(basis)
    D_ex = np.zeros((d_int, d_int, d_int, d_int), dtype=np.float64)
    for al in range(d_int):
        for be in range(d_int):
            for ga in range(al, d_int):
                S1 = m54.sandwich(basis[al], basis[be], basis[ga])
                S = S1 if al == ga else 0.5 * (S1 + m54.sandwich(basis[ga], basis[be], basis[al]))
                coeffs = np.array([float(np.vdot(S, basis[de])) for de in range(d_int)])
                D_ex[al, be, ga, :] = coeffs
                D_ex[ga, be, al, :] = coeffs

    u_int_star = np.zeros(d_int)
    u_int_star[0] = (-np.sqrt(5.0) / 60.0) * np.sqrt(120.0)
    for c in range(3):
        u_int_star[1 + c] = (np.sqrt(5.0) / 12.0) * np.sqrt(8.0)
    u_int_star /= np.linalg.norm(u_int_star)
    phi = 0.25 * np.pi
    d_gen = sorted([np.cos(2.0 * np.pi * k / 3.0 + phi) for k in range(3)], reverse=True)
    u_int_pert = u_int_star.copy()
    for c in range(3):
        u_int_pert[1 + c] *= (1.0 + 1e-3 * d_gen[c])
    u_int_pert /= np.linalg.norm(u_int_pert)
    u_ext1 = np.array([1.0, np.sqrt(3.0), 1.0, np.sqrt(3.0)]) / np.sqrt(8.0)

    def tri_exact_K(X, K):
        ext_shape = (4,) * K
        N_ext = 4 ** K
        P = np.zeros((d_int, d_int) + ext_shape, dtype=np.float64)
        for al in range(d_int):
            for ga in range(al, d_int):
                y = X[..., al] * X[..., ga]
                for _ in range(K):
                    y = np.tensordot(y, M4, axes=([0], [0]))
                P[al, ga] = y
                P[ga, al] = y
        P_flat = P.reshape(d_int, d_int, N_ext)
        X_flat = X.reshape(N_ext, d_int)
        Q = np.einsum("abgd,agi->bdi", D_ex, P_flat)
        return np.einsum("ib,bdi->id", X_flat, Q).reshape(ext_shape + (d_int,))

    def eval_wall(K, n_steps):
        uK = u_ext1.copy()
        eRK = np.array([0.0, 0.0, 1.0, 0.0])
        eQK = np.array([0.0, 0.0, 0.0, 1.0])
        for _ in range(K - 1):
            uK = np.multiply.outer(uK, u_ext1)
            eRK = np.multiply.outer(eRK, np.array([0.0, 0.0, 1.0, 0.0]))
            eQK = np.multiply.outer(eQK, np.array([0.0, 0.0, 0.0, 1.0]))
        uK_pert = (uK + 1e-3 * (eRK + eQK))
        uK_pert /= np.linalg.norm(uK_pert)
        X0 = np.multiply.outer(uK_pert, u_int_pert)
        X0 /= float(np.linalg.norm(X0))

        lo, hi = 0.688, 0.704
        for _ in range(10):  # 精度 0.016 / 1024 = 1.5e-5
            mid = 0.5 * (lo + hi)
            X = X0.copy()
            for _ in range(n_steps):
                TX = tri_exact_K(X, K)
                nT = float(np.linalg.norm(TX))
                if nT < 1e-30:
                    break
                sgn = 1.0 if float(np.sum(TX * X)) >= 0 else -1.0
                Xn = (1.0 - mid) * X + mid * (sgn * TX / nT)
                X = Xn / float(np.linalg.norm(Xn))
            yl3 = float(np.linalg.norm(X[..., 1:4]))
            if yl3 > 0.1:
                lo = mid
            else:
                hi = mid
        return 0.5 * (lo + hi)

    log("\n[1] Even-shell exact 7D-closure matter wall kappa_wall(K) vs 23/124 R=0.697178 (T = 1 - kappa_wall):")
    log(f"   {'K':>2s} | {'n_steps':>7s} | {'kappa_wall(K)':>14s} | {'T = 1 - k_wall':>14s} | {'4pi / T^2':>12s} | {'diff vs 137.036':>16s}")
    log("   " + "-" * 78)
    for K, n_st in [(2, 300), (2, 600), (4, 300), (4, 600), (6, 200)]:
        kw = eval_wall(K, n_st)
        Tv = 1.0 - kw
        ainv = 4.0 * np.pi / (Tv ** 2)
        log(f"   {K:2d} | {n_st:7d} | {kw:14.6f} | {Tv:14.6f} | {ainv:12.4f} | {ainv - alpha_inv_exp:+16.4f}")

    # 比較：純 54D 単独の物質壁 (検証 P: n=1000 で 0.69275)
    kw_54 = 0.69275
    log(f"   54D alone (Verif P, n=1000): k_wall ≈ {kw_54:.5f}, T = {1-kw_54:.5f}, 4pi/T^2 = {4*np.pi/(1-kw_54)**2:.4f} (diff = {4*np.pi/(1-kw_54)**2 - alpha_inv_exp:+.4f})")
    log("   Verdict on [1]: Check whether kappa_wall(K, n->inf) converges to 0.693 (pure 54D wall, 4pi/T^2 ≈ 133.1)")
    log("   or stays locked above 0.697! Notice n=300 vs n=600 shows the finite-time drift cleanly.")

    # =========================================================================
    # [2] ルート α-1：α_em = (3/8) * kappa_1^2 / (4*pi) の精密評価
    # =========================================================================
    log("\n[2] Route alpha-1: Bare unified coupling g = kappa_1 with sin^2(theta_W)=3/8 and 3D 1/(4*pi):")
    k1_exact_137 = np.sqrt(4.0 * np.pi * (8.0 / 3.0) / alpha_inv_exp)
    log(f"    Required kappa_1 for exact 1/137.036: kappa_1* = {k1_exact_137:.8f}")
    for k1_val, src in [
        (0.4832, "Part XI triple-lock (kq=0.6408, k2=0.1182)"),
        (0.4839, "Part XI upper kq=0.6415, k2=0.1182"),
        (0.4945, "exact match to 137.036"),
        (0.5000, "exact 1/2"),
    ]:
        a_inv = 4.0 * np.pi / ((3.0 / 8.0) * (k1_val ** 2))
        log(f"    kappa_1 = {k1_val:.4f} ({src:44s}) -> alpha^-1 = {a_inv:8.3f} (rel diff = {(a_inv/alpha_inv_exp - 1)*100:+.2f}%)")

    # =========================================================================
    # [3] ルート α-2：1 ループ SM/QED 対数 RG 走行（GUT 端 -> M_Z -> m_e）
    # =========================================================================
    log("\n[3] Route alpha-2: Standard 1-loop SM/QED logarithmic RG running from bare GUT values:")
    # 標準模型 1 ループ QED/SM:
    #   alpha_em^-1(mu) = alpha_em^-1(M_GUT) + (b_em / (2*pi)) * ln(M_GUT / mu)
    #   ここで M_GUT -> M_Z (SM 3 世代 + 1 Higgs):
    #     b_1 = 41/10, b_2 = -19/6  =>  b_em(SM) = (5/3) b_1 + b_2 = 41/6 - 19/6 = +22/6 = +11/3
    #     (注: M_Z 以下では W ボソンが落ちて QED フェルミオンのみ: sum Q_f^2 = 3*(3*(4/9+1/9)+1) = 8 => -4/3 * sum Q^2 = -32/3?
    #      正確には d(alpha^-1)/d(ln mu) = -2/(3*pi) * sum_f N_c Q_f^2 (荷電フェルミオン遮蔽で低エネほど alpha^-1 が増大！))
    #   M_Z (91.1876 GeV) -> m_e (0.511 MeV) の既知の QED 走行:
    #     alpha_em^-1(0) - alpha_em^-1(M_Z) = 137.036 - 127.951 = +9.085
    #   M_GUT (~2e16 GeV) -> M_Z (91.2 GeV): ln(M_GUT / M_Z) ≈ 33.03
    #     1-loop SM (with W boson anti-screening +11/3, actually alpha_em^-1 = (5/3)alpha_1^-1 + alpha_2^-1):
    #     alpha_1^-1(M_Z) = alpha_GUT^-1 + (41/10)/(2*pi) * ln(M_GUT/M_Z)
    #     alpha_2^-1(M_Z) = alpha_GUT^-1 + (-19/6)/(2*pi) * ln(M_GUT/M_Z)
    #     => alpha_em^-1(M_Z) = (8/3)*alpha_GUT^-1 + ((5/3)*(41/10) - 19/6)/(2*pi) * ln(M_GUT/M_Z)
    #                         = (8/3)*alpha_GUT^-1 + (11/3)/(2*pi) * ln(M_GUT/M_Z)
    ln_GUT_MZ = np.log(2.0e16 / 91.1876)  # 33.025
    delta_SM = (11.0 / 3.0) / (2.0 * np.pi) * ln_GUT_MZ  # +19.27
    delta_QED_low = 137.036 - 127.951                    # +9.085
    log(f"    1-loop SM shift (M_GUT=2e16 GeV -> M_Z): Delta(alpha_em^-1) = +{delta_SM:.2f}")
    log(f"    QED shift (M_Z -> m_e):                  Delta(alpha_em^-1) = +{delta_QED_low:.2f}")
    log(f"    Total shift M_GUT -> m_e:                Delta(alpha_em^-1) = +{delta_SM + delta_QED_low:.2f}")
    for a_gut_inv, label in [
        (25.76, "Verification W (K=12, g_diag=0.6984 -> g^2/4pi)"),
        (40.76, "Non-SUSY SM GUT (alpha_GUT^-1 ≈ 40.8)"),
        (4 * np.pi / (0.4832 ** 2), "Route alpha-1 bare alpha_GUT^-1 = 4pi/kappa_1^2"),
        (4 * np.pi / 0.4832, "Linear kappa_1: alpha_GUT^-1 = 4pi/kappa_1"),
    ]:
        a_em_gut = (8.0 / 3.0) * a_gut_inv
        a_em_0 = a_em_gut + delta_SM + delta_QED_low
        log(f"    alpha_GUT^-1 = {a_gut_inv:6.2f} ({label:48s}) -> bare em={a_em_gut:6.2f} -> at m_e: {a_em_0:7.2f}")

    log(f"\nElapsed: {time.time() - t0:.2f} s")
    with open(OUT, "w", encoding="utf-8") as f:
        f.write("\n".join(_lines) + "\n")
    log(f"Saved to {OUT}")


if __name__ == "__main__":
    main()
