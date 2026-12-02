#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
検証 R：外部多殻 O_8^{⊗K} × 内部 54D (a, y1, y2, y3) の 1 ステップ結合緩和 G_κ における
物質存在上限壁 κ_wall(K) の K = 1, 2, 3, 4, 5 精密二分探索（精度 1e-4）と、
K ごとの外部 R/Q セクター間 3 世代階層比の計測。

乱数なし・新規割り算なし。
"""
import time
import numpy as np

from bm_product_algebra_tables_v0 import make_mult_table
import hexagon_exp6_54d_kappa_v0 as m54
import hexagon_exp10_54d_symmetry_restricted_v0 as e10
from tri_loop_o8_multishell_dynamics_v0 import sandwich_8d

OUT = "results/tri_loop_coupled_matter_wall_K1_5_v0.txt"
_lines = []


def log(s=""):
    print(s, flush=True)
    _lines.append(str(s))


def main():
    t0 = time.time()
    log("=" * 98)
    log("Verification R: Precision binary search of matter existence wall kappa_wall(K) for K = 1..5")
    log("=" * 98)

    # 外部 4x4 行列 M4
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
            S = sandwich_8d(E4[a], E4[b], E4[a])
            M4[a, b] = float(np.vdot(S, E4[b]))

    # 内部 54D 4 基底の対称化サンドイッチ D4
    Bf = e10.base_f()
    Bcc = [e10.base_cd(c, c, False) for c in range(3)]
    U4 = [Bf / np.linalg.norm(Bf)] + [B / np.linalg.norm(B) for B in Bcc]
    D4 = np.zeros((4, 4, 4, 4), dtype=np.float64)
    for al in range(4):
        for be in range(4):
            for ga in range(al, 4):
                S1 = m54.sandwich(U4[al], U4[be], U4[ga])
                S_sym = S1 if al == ga else 0.5 * (S1 + m54.sandwich(U4[ga], U4[be], U4[al]))
                coeffs = np.array([float(np.vdot(S_sym, U4[de])) for de in range(4)])
                D4[al, be, ga, :] = coeffs
                D4[ga, be, al, :] = coeffs

    u_int_star = np.array([
        (-np.sqrt(5.0) / 60.0) * np.sqrt(120.0),
        (np.sqrt(5.0) / 12.0) * np.sqrt(8.0),
        (np.sqrt(5.0) / 12.0) * np.sqrt(8.0),
        (np.sqrt(5.0) / 12.0) * np.sqrt(8.0),
    ])
    u_int_star = u_int_star / np.linalg.norm(u_int_star)
    phi = 0.25 * np.pi
    d_gen = sorted([np.cos(2.0 * np.pi * k / 3.0 + phi) for k in range(3)], reverse=True)
    u_int_pert = u_int_star.copy()
    for c in range(3):
        u_int_pert[1 + c] *= (1.0 + 1e-3 * d_gen[c])
    u_int_pert = u_int_pert / np.linalg.norm(u_int_pert)
    u_ext1 = np.array([1.0, np.sqrt(3.0), 1.0, np.sqrt(3.0)]) / np.sqrt(8.0)

    def tri_coupled_K(X, K):
        ext_shape = (4,) * K
        N_ext = 4 ** K
        P = np.zeros((4, 4) + ext_shape, dtype=np.float64)
        for al in range(4):
            for ga in range(al, 4):
                y = X[..., al] * X[..., ga]
                for _ in range(K):
                    y = np.tensordot(y, M4, axes=([0], [0]))
                P[al, ga] = y
                P[ga, al] = y
        P_flat = P.reshape(4, 4, N_ext)
        X_flat = X.reshape(N_ext, 4)
        Q = np.einsum("abgd,agi->bdi", D4, P_flat)
        out_flat = np.einsum("ib,bdi->id", X_flat, Q)
        return out_flat.reshape(ext_shape + (4,))

    def run_1step(K, kap, n_steps=300):
        uK = u_ext1.copy()
        eRK = np.array([0.0, 0.0, 1.0, 0.0])
        eQK = np.array([0.0, 0.0, 0.0, 1.0])
        for _ in range(K - 1):
            uK = np.multiply.outer(uK, u_ext1)
            eRK = np.multiply.outer(eRK, np.array([0.0, 0.0, 1.0, 0.0]))
            eQK = np.multiply.outer(eQK, np.array([0.0, 0.0, 0.0, 1.0]))
        uK_pert = uK + 1e-3 * (eRK + eQK)
        uK_pert = uK_pert / np.linalg.norm(uK_pert)
        X = np.multiply.outer(uK_pert, u_int_pert)
        X = X / float(np.linalg.norm(X))
        for _ in range(n_steps):
            TX = tri_coupled_K(X, K)
            nT = float(np.linalg.norm(TX))
            if nT < 1e-30:
                break
            sgn = 1.0 if float(np.sum(TX * X)) >= 0 else -1.0
            Xn = (1.0 - kap) * X + kap * (sgn * TX / nT)
            X = Xn / float(np.linalg.norm(Xn))
        y_tot = float(np.linalg.norm(X[..., 1:]))
        vR = X[(2,) * K]
        vQ = X[(3,) * K]
        nR, nQ = float(np.linalg.norm(vR)), float(np.linalg.norm(vQ))
        r21_R = abs(vR[2] / vR[1]) if abs(vR[1]) > 1e-15 else np.nan
        r21_Q = abs(vQ[2] / vQ[1]) if abs(vQ[1]) > 1e-15 else np.nan
        return y_tot, nQ / max(nR, 1e-15), r21_Q / r21_R if (not np.isnan(r21_R) and r21_R > 0) else np.nan

    log("\n[1] Binary search for matter existence upper wall kappa_wall(K) (300 steps, survival: |Y_tot| > 0.1):")
    log(f"   {'K':>2s} | {'dim(ext*54)':>12s} | {'kappa_wall(K)':>14s} | {'at k=0.4832: |Y_tot|':>20s} | {'|Q|/|R|':>9s} | {'(y2/y1)_Q/(y2/y1)_R':>20s}")
    log("   " + "-" * 92)

    for K in (1, 2, 3, 4, 5):
        lo, hi = 0.50, 0.76
        for _ in range(12):  # width = 0.26 / 4096 ≈ 6.3e-5
            mid = 0.5 * (lo + hi)
            yt, _, _ = run_1step(K, mid, n_steps=300)
            if yt > 0.1:
                lo = mid
            else:
                hi = mid
        kw = 0.5 * (lo + hi)
        yt_ref, qr_ref, gen_split = run_1step(K, 0.4832, n_steps=150)
        log(f"   {K:2d} | {8**K * 54:12,d} | {kw:14.5f} | {yt_ref:20.6f} | {qr_ref:9.5f} | {gen_split:20.6f}")

    # [2] 300 ステップ後の K=1..5 における κ = 0.6408 (Part XI クォーク) の生存確認
    log("\n[2] Survival & R/Q hierarchy split at Part XI quark value kappa_q = 0.6408 (150 steps):")
    for K in (1, 2, 3, 4, 5):
        yt, qr, gs = run_1step(K, 0.6408, n_steps=150)
        log(f"   K={K}: |Y_tot|={yt:.6f}, |Q|/|R|={qr:.5f}, (y2/y1)_Q/(y2/y1)_R={gs:.6f}")

    log(f"\nElapsed: {time.time() - t0:.2f} s")
    with open(OUT, "w", encoding="utf-8") as f:
        f.write("\n".join(_lines) + "\n")
    log(f"Saved to {OUT}")


if __name__ == "__main__":
    main()
