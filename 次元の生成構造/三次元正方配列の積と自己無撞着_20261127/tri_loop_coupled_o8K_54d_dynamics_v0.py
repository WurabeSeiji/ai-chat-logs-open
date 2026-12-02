#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
検証 Q：外部多殻 O_8^{⊗K} (K = 1, 2, 3) と内部 54 次元結晶 U* の対角 4 基底 (a, y1, y2, y3) の
直積結合系 V_ext^{⊗K} ⊗ V_int における厳密結合動力学（432D / 3,456D / 27,648D テンソルの縮約）。

1. 内部 4 基底 {u_a, u_1, u_2, u_3} の対称化サンドイッチ S_sym(u_α, u_β, u_γ) = (S(α,β,γ)+S(γ,β,α))/2 の
   閉包漏れを 54D 直接計算で厳密検算する。
2. 結合系 O_8^{⊗K} ⊗ U* での G_κ^{(2)} 動力学を走査し：
   (a) 内部の物質存在上限壁 κ_wall ≈ 0.693 が外部 O_8^{⊗K} との結合でどう動くか
   (b) 外部の R 先行凝縮（偶数 K=2）および R/Q 共存（奇数 K=3）のとき、
       外部の R セクターに乗る 3 世代階層と Q セクターに乗る 3 世代階層がどう分離・ロックするか
   を乱数なし・新規割り算なしで計測する。
"""
import time
import numpy as np

from bm_product_algebra_tables_v0 import make_mult_table
import hexagon_exp6_54d_kappa_v0 as m54
import hexagon_exp10_54d_symmetry_restricted_v0 as e10
from tri_loop_o8_multishell_dynamics_v0 import sandwich_8d

OUT = "results/tri_loop_coupled_o8K_54d_dynamics_v0.txt"
_lines = []


def log(s=""):
    print(s, flush=True)
    _lines.append(str(s))


def main():
    t0 = time.time()
    log("=" * 98)
    log("Verification Q: Exact coupled dynamics of O_8^{⊗K} ⊗ 54D (a, y1, y2, y3) for K = 1, 2, 3")
    log("=" * 98)

    # 1. 外部 4x4 相互作用行列 M4
    O8_raw = np.array(make_mult_table(8), dtype=np.float64)
    groups = [[0], [1, 2, 3], [4], [5, 6, 7]]
    names_ext = ["t", "xyz", "R", "Q"]
    E4 = []
    for g in groups:
        P = np.zeros((8, 8, 8), dtype=np.float64)
        for j in g:
            P[:, j, :] = O8_raw[:, j, :]
        E4.append(P / np.linalg.norm(P))
    M4 = np.zeros((4, 4), dtype=np.float64)
    for a in range(4):
        for b in range(4):
            S = sandwich_8d(E4[a], E4[b], E4[a])
            M4[a, b] = float(np.vdot(S, E4[b]))

    # 2. 内部 54D の正規直交 4 基底 {u_a, u_1, u_2, u_3}
    Bf = e10.base_f()
    Bcc = [e10.base_cd(c, c, False) for c in range(3)]
    U4 = [Bf / np.linalg.norm(Bf)] + [B / np.linalg.norm(B) for B in Bcc]
    names_int = ["a", "y1", "y2", "y3"]

    # 対称化サンドイッチ S_sym(α, β, γ) = (S(α,β,γ) + S(γ,β,α)) / 2 の閉包検算！
    D4 = np.zeros((4, 4, 4, 4), dtype=np.float64)
    max_leak_int = 0.0
    leak_list = []
    for al in range(4):
        for be in range(4):
            for ga in range(al, 4):
                S1 = m54.sandwich(U4[al], U4[be], U4[ga])
                S_sym = S1 if al == ga else 0.5 * (S1 + m54.sandwich(U4[ga], U4[be], U4[al]))
                coeffs = np.array([float(np.vdot(S_sym, U4[de])) for de in range(4)])
                rec = sum(coeffs[de] * U4[de] for de in range(4))
                nS = float(np.linalg.norm(S_sym))
                if nS > 1e-14:
                    lk = float(np.linalg.norm(S_sym - rec) / nS)
                    if lk > max_leak_int:
                        max_leak_int = lk
                    if lk > 1e-10:
                        leak_list.append((names_int[al], names_int[be], names_int[ga], lk))
                D4[al, be, ga, :] = coeffs
                D4[ga, be, al, :] = coeffs

    log(f"\n[1] Internal 54D 4-basis {{a, y1, y2, y3}} symmetrized sandwich closure check:")
    log(f"    max relative leak outside 4D internal basis = {max_leak_int:.3e}")
    if leak_list:
        log(f"    Note: {len(leak_list)} triples have non-zero component outside 4D (non-Lambda^3 symmetric part):")
        for item in leak_list[:8]:
            log(f"      S_sym({item[0]}, {item[1]}, {item[2]}): leak = {item[3]:.4f}")

    # 検算：U* (a, y, y, y) の単位ベクトルでの Tri 誤差（4D 射影版 vs 54D 直接）
    # ||Bf|| = sqrt(120), ||Bcc|| = sqrt(8). U* has a* = -sqrt(5)/60, y* = sqrt(5)/12
    # => u_int = [a* * sqrt(120), y* * sqrt(8), y* * sqrt(8), y* * sqrt(8)]
    u_int_star = np.array([
        (-np.sqrt(5.0) / 60.0) * np.sqrt(120.0),
        (np.sqrt(5.0) / 12.0) * np.sqrt(8.0),
        (np.sqrt(5.0) / 12.0) * np.sqrt(8.0),
        (np.sqrt(5.0) / 12.0) * np.sqrt(8.0),
    ])
    u_int_star = u_int_star / np.linalg.norm(u_int_star)
    tr_int_star = np.einsum("a,b,c,abcd->d", u_int_star, u_int_star, u_int_star, D4)
    lam_int_chk = float(np.dot(tr_int_star, u_int_star))
    err_int_star = float(np.linalg.norm(tr_int_star - lam_int_chk * u_int_star))
    log(f"    U* fixed-point check on D4: lam = {lam_int_chk:.10f} (= 1/162 = {1/162:.10f}), err = {err_int_star:.2e}")

    # 結合系 Tri(X) for X of shape (4,)*K + (4,)
    def tri_coupled_K(X, K):
        # X: shape (4,)*K + (4,)  [ext indices, int index]
        # out[..., de] = sum_{al, be, ga} D4[al, be, ga, de] * X[..., be] * (M4^T)^{⊗K}(X[..., al] * X[..., ga])
        # Compute W[al, ga, ...] = (M4^T)^{⊗K}(X[..., al] * X[..., ga]) for all 4x4 pairs
        ext_shape = (4,) * K
        out = np.zeros_like(X)
        # Precompute P_ag = (M4^T)^{⊗K}(X[..., al] * X[..., ga])
        P = np.zeros((4, 4) + ext_shape, dtype=np.float64)
        for al in range(4):
            for ga in range(al, 4):
                y = X[..., al] * X[..., ga]
                for _ in range(K):
                    y = np.tensordot(y, M4, axes=([0], [0]))
                P[al, ga] = y
                P[ga, al] = y
        # Contract: out[..., de] = sum_{al, be, ga} D4[al, be, ga, de] * X[..., be] * P[al, ga, ...]
        # First contract al, ga with D4 -> Q[be, de, ...]
        # Flatten ext to N_ext = 4^K
        N_ext = 4 ** K
        P_flat = P.reshape(4, 4, N_ext)
        X_flat = X.reshape(N_ext, 4)
        # Q[be, de, idx] = sum_{al, ga} D4[al, be, ga, de] * P_flat[al, ga, idx]
        Q = np.einsum("abgd,agi->bdi", D4, P_flat)  # (4, 4, N_ext)
        out_flat = np.einsum("ib,bdi->id", X_flat, Q)
        return out_flat.reshape(ext_shape + (4,))

    def F2_coupled_K(X, K):
        Y = tri_coupled_K(X, K)
        Y = Y / float(np.linalg.norm(Y))
        Z = tri_coupled_K(Y, K)
        return Z / float(np.linalg.norm(Z))

    # 検算：結合真空 u_O8^{⊗K} ⊗ U* の F^2 固定点誤差！
    u_ext1 = np.array([1.0, np.sqrt(3.0), 1.0, np.sqrt(3.0)]) / np.sqrt(8.0)
    for K_chk in (1, 2, 3):
        uK = u_ext1.copy()
        for _ in range(K_chk - 1):
            uK = np.multiply.outer(uK, u_ext1)
        X0 = np.multiply.outer(uK, u_int_star)
        err_fp = float(np.linalg.norm(F2_coupled_K(X0, K_chk) - X0))
        log(f"    Coupled vacuum H^({K_chk}) = O_8^{{⊗{K_chk}}} ⊗ U* F^2 fixed-point err = {err_fp:.2e}")

    # [2] 結合系 O_8^{⊗K} ⊗ U* (K = 1, 2, 3) の 2 ステップ緩和 G_κ^{(2)} 走査！
    #     初期値: 外部に 1e-3*(e_R^{⊗K} + e_Q^{⊗K})、内部に 1e-3*Z_3(phi=0.25*pi) を同時投入！
    log("\n[2] Coupled 2-step relaxation G_kappa^(2) (150 steps) on O_8^{⊗K} ⊗ 54D (a, y1, y2, y3):")
    log("    Initial perturbation: ext +1e-3*(e_R^{⊗K}+e_Q^{⊗K}), int +1e-3*Z_3(phi=0.25*pi) simultaneously.")
    phi = 0.25 * np.pi
    d_gen = sorted([np.cos(2.0 * np.pi * k / 3.0 + phi) for k in range(3)], reverse=True)
    u_int_pert = u_int_star.copy()
    for c in range(3):
        u_int_pert[1 + c] *= (1.0 + 1e-3 * d_gen[c])
    u_int_pert = u_int_pert / np.linalg.norm(u_int_pert)

    for K in (1, 2, 3):
        uK = u_ext1.copy()
        eRK = np.array([0.0, 0.0, 1.0, 0.0])
        eQK = np.array([0.0, 0.0, 0.0, 1.0])
        for _ in range(K - 1):
            uK = np.multiply.outer(uK, u_ext1)
            eRK = np.multiply.outer(eRK, np.array([0.0, 0.0, 1.0, 0.0]))
            eQK = np.multiply.outer(eQK, np.array([0.0, 0.0, 0.0, 1.0]))
        uK_pert = uK + 1e-3 * (eRK + eQK)
        uK_pert = uK_pert / np.linalg.norm(uK_pert)

        # R^{⊗K} と Q^{⊗K} のインデックス
        idx_R = (2,) * K
        idx_Q = (3,) * K

        log(f"\n   === K = {K} (coupled tensor dim = {8**K * 54:,d}, closed subspace dim = {4**K * 4}) ===")
        log(f"   {'kappa':>6s} | {'||X_R||':>8s} | {'||X_Q||':>8s} | {'|Q|/|R|':>9s} || {'[R] y2/y1':>10s} | {'[R] y3/y2':>9s} || {'[Q] y2/y1':>10s} | {'[Q] y3/y2':>9s} | {'|Y_tot|':>8s}")
        log("   " + "-" * 96)
        for kap in (0.25, 0.4832, 0.55, 0.6408, 0.68, 0.6902, 0.70, 0.75, 0.85, 1.00):
            X = np.multiply.outer(uK_pert, u_int_pert)
            X = X / float(np.linalg.norm(X))
            for _ in range(150):
                F2X = F2_coupled_K(X, K)
                Xn = (1.0 - kap) * X + kap * F2X
                X = Xn / float(np.linalg.norm(Xn))
            # 外部 R^{⊗K} スライスと Q^{⊗K} スライスに乗っている内部 4 成分 (a, y1, y2, y3) を読出し！
            vR = X[idx_R]  # (4,)
            vQ = X[idx_Q]  # (4,)
            nR = float(np.linalg.norm(vR))
            nQ = float(np.linalg.norm(vQ))
            y_tot = float(np.linalg.norm(X[..., 1:]))
            r21_R = abs(vR[2] / vR[1]) if abs(vR[1]) > 1e-15 else np.nan
            r32_R = abs(vR[3] / vR[2]) if abs(vR[2]) > 1e-15 else np.nan
            r21_Q = abs(vQ[2] / vQ[1]) if abs(vQ[1]) > 1e-15 else np.nan
            r32_Q = abs(vQ[3] / vQ[2]) if abs(vQ[2]) > 1e-15 else np.nan
            log(
                f"   {kap:6.4f} | {nR:8.5f} | {nQ:8.5f} | {nQ/max(nR,1e-15):9.5f} || "
                f"{r21_R:10.3e} | {r32_R:9.5f} || {r21_Q:10.3e} | {r32_Q:9.5f} | {y_tot:8.5f}"
            )

    # [3] 1 ステップ緩和 G_kappa（内部 54D の負乗数 mu_r = -21/8, -1.898 を安定化するため！）
    log("\n[3] Coupled 1-step relaxation G_kappa (150 steps) on O_8^{⊗K} ⊗ 54D (a, y1, y2, y3):")
    log("    (Note: 2-step F^2 squares mu_r -> +6.89 > 1 so Y always collapses; 1-step G_kappa stabilizes internal matter!)")
    for K in (1, 2, 3):
        uK = u_ext1.copy()
        eRK = np.array([0.0, 0.0, 1.0, 0.0])
        eQK = np.array([0.0, 0.0, 0.0, 1.0])
        for _ in range(K - 1):
            uK = np.multiply.outer(uK, u_ext1)
            eRK = np.multiply.outer(eRK, np.array([0.0, 0.0, 1.0, 0.0]))
            eQK = np.multiply.outer(eQK, np.array([0.0, 0.0, 0.0, 1.0]))
        uK_pert = uK + 1e-3 * (eRK + eQK)
        uK_pert = uK_pert / np.linalg.norm(uK_pert)
        idx_R = (2,) * K
        idx_Q = (3,) * K

        log(f"\n   === 1-step G_kappa: K = {K} ===")
        log(f"   {'kappa':>6s} | {'||X_R||':>8s} | {'||X_Q||':>8s} | {'|Q|/|R|':>9s} || {'[R] y2/y1':>10s} | {'[R] y3/y2':>9s} || {'[Q] y2/y1':>10s} | {'[Q] y3/y2':>9s} | {'|Y_tot|':>8s}")
        log("   " + "-" * 96)
        for kap in (0.25, 0.4832, 0.55, 0.6408, 0.68, 0.6902, 0.70, 0.75):
            X = np.multiply.outer(uK_pert, u_int_pert)
            X = X / float(np.linalg.norm(X))
            for _ in range(150):
                TX = tri_coupled_K(X, K)
                nT = float(np.linalg.norm(TX))
                if nT < 1e-30:
                    break
                sgn = 1.0 if float(np.sum(TX * X)) >= 0 else -1.0
                Xn = (1.0 - kap) * X + kap * (sgn * TX / nT)
                X = Xn / float(np.linalg.norm(Xn))
            vR = X[idx_R]
            vQ = X[idx_Q]
            nR = float(np.linalg.norm(vR))
            nQ = float(np.linalg.norm(vQ))
            y_tot = float(np.linalg.norm(X[..., 1:]))
            r21_R = abs(vR[2] / vR[1]) if abs(vR[1]) > 1e-15 else np.nan
            r32_R = abs(vR[3] / vR[2]) if abs(vR[2]) > 1e-15 else np.nan
            r21_Q = abs(vQ[2] / vQ[1]) if abs(vQ[1]) > 1e-15 else np.nan
            r32_Q = abs(vQ[3] / vQ[2]) if abs(vQ[2]) > 1e-15 else np.nan
            log(
                f"   {kap:6.4f} | {nR:8.5f} | {nQ:8.5f} | {nQ/max(nR,1e-15):9.5f} || "
                f"{r21_R:10.3e} | {r32_R:9.5f} || {r21_Q:10.3e} | {r32_Q:9.5f} | {y_tot:8.5f}"
            )

    log(f"\nElapsed: {time.time() - t0:.2f} s")
    with open(OUT, "w", encoding="utf-8") as f:
        f.write("\n".join(_lines) + "\n")
    log(f"Saved to {OUT}")


if __name__ == "__main__":
    main()
