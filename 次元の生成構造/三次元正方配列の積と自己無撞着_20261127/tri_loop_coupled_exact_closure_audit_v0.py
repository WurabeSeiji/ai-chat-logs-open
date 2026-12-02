#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
検証 S（厳密監査）：検証 Q・R で残っていた内部 4 基底の閉包漏れ（0.5774 / 0.8165）を、
対称化サンドイッチ S_sym の自動閉包生成（Gram-Schmidt）により漏れ < 1e-13 の
完全閉包空間（次元 d）へ拡張し、近似ゼロの厳密結合動力学 O_8^{⊗K} ⊗ V_int^{(exact)}
で検証 Q・R の 3 結果：
  (1) 偶数殻 (K=2, 4) の物質存在上限壁 κ_wall ≈ 0.699
  (2) 奇数殻 (K=1, 3, 5) での K=3 唯一選択（K=5 崩壊）
  (3) K=3 での外部 R vs Q 3 世代階層分裂（約 3.4 倍）
が完全閉包でも成り立つか、射影の産物かを厳密に白黒判定する。

乱数なし・新規割り算なし。
"""
import time
import numpy as np

from bm_product_algebra_tables_v0 import make_mult_table
import hexagon_exp6_54d_kappa_v0 as m54
import hexagon_exp10_54d_symmetry_restricted_v0 as e10
from tri_loop_o8_multishell_dynamics_v0 import sandwich_8d

OUT = "results/tri_loop_coupled_exact_closure_audit_v0.txt"
_lines = []


def log(s=""):
    print(s, flush=True)
    _lines.append(str(s))


def main():
    t0 = time.time()
    log("=" * 98)
    log("Verification S: Exact zero-leak internal closure audit of coupled O_8^{⊗K} ⊗ 54D (K = 1..5)")
    log("=" * 98)

    # 1. 外部 4x4 行列 M4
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

    # 2. 内部 54D 対称化サンドイッチの完全閉包を Gram-Schmidt で自動生成！
    Bf = e10.base_f()
    Bcc = [e10.base_cd(c, c, False) for c in range(3)]
    basis = [Bf / np.linalg.norm(Bf)] + [B / np.linalg.norm(B) for B in Bcc]

    # 閉包生成（最大 20 次元まで安全上限）
    for rnd in range(5):
        d_cur = len(basis)
        added = 0
        # 既知の基底すべてから S_sym(al, be, ga) を生成して残差を拾う
        # 計算量削減のため新しい基底が絡む組のみでもいいが、d <= 12 なら全組でも瞬時
        for al in range(d_cur):
            for be in range(d_cur):
                for ga in range(al, d_cur):
                    S1 = m54.sandwich(basis[al], basis[be], basis[ga])
                    S = S1 if al == ga else 0.5 * (S1 + m54.sandwich(basis[ga], basis[be], basis[al]))
                    # 既存基底へ射影
                    R = S.copy()
                    for b in basis:
                        R = R - float(np.vdot(R, b)) * b
                    nR = float(np.linalg.norm(R))
                    nS = float(np.linalg.norm(S))
                    if nS > 1e-13 and nR / nS > 1e-10:
                        # 2 回目 Gram-Schmidt で直交精度確保
                        for b in basis:
                            R = R - float(np.vdot(R, b)) * b
                        basis.append(R / float(np.linalg.norm(R)))
                        added += 1
                        if len(basis) >= 20:
                            break
                if len(basis) >= 20:
                    break
            if len(basis) >= 20:
                break
        log(f"   Closure round {rnd+1}: dim {d_cur} -> {len(basis)} (added {added})")
        if added == 0:
            break

    d_int = len(basis)
    # 完全閉包テンソル D_ex[al, be, ga, de] を構築し、最大漏れを厳密検算！
    D_ex = np.zeros((d_int, d_int, d_int, d_int), dtype=np.float64)
    max_leak = 0.0
    for al in range(d_int):
        for be in range(d_int):
            for ga in range(al, d_int):
                S1 = m54.sandwich(basis[al], basis[be], basis[ga])
                S = S1 if al == ga else 0.5 * (S1 + m54.sandwich(basis[ga], basis[be], basis[al]))
                coeffs = np.array([float(np.vdot(S, basis[de])) for de in range(d_int)])
                rec = sum(coeffs[de] * basis[de] for de in range(d_int))
                nS = float(np.linalg.norm(S))
                if nS > 1e-14:
                    lk = float(np.linalg.norm(S - rec) / nS)
                    if lk > max_leak:
                        max_leak = lk
                D_ex[al, be, ga, :] = coeffs
                D_ex[ga, be, al, :] = coeffs

    log(f"\n[1] Exact internal closure achieved: dim = {d_int} (original 4 Lambda^3 + {d_int - 4} non-Lambda^3), max_leak = {max_leak:.3e}")

    # 初期内部ベクトル（先頭 4 成分のみ非ゼロ：U* + 1e-3 * Z_3(phi=0.25*pi)）
    u_int_star = np.zeros(d_int)
    u_int_star[0] = (-np.sqrt(5.0) / 60.0) * np.sqrt(120.0)
    for c in range(3):
        u_int_star[1 + c] = (np.sqrt(5.0) / 12.0) * np.sqrt(8.0)
    u_int_star = u_int_star / np.linalg.norm(u_int_star)

    phi = 0.25 * np.pi
    d_gen = sorted([np.cos(2.0 * np.pi * k / 3.0 + phi) for k in range(3)], reverse=True)
    u_int_pert = u_int_star.copy()
    for c in range(3):
        u_int_pert[1 + c] *= (1.0 + 1e-3 * d_gen[c])
    u_int_pert = u_int_pert / np.linalg.norm(u_int_pert)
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
        out_flat = np.einsum("ib,bdi->id", X_flat, Q)
        return out_flat.reshape(ext_shape + (d_int,))

    def run_1step_exact(K, kap, n_steps=300):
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
            TX = tri_exact_K(X, K)
            nT = float(np.linalg.norm(TX))
            if nT < 1e-30:
                break
            sgn = 1.0 if float(np.sum(TX * X)) >= 0 else -1.0
            Xn = (1.0 - kap) * X + kap * (sgn * TX / nT)
            X = Xn / float(np.linalg.norm(Xn))
        y_lam3 = float(np.linalg.norm(X[..., 1:4]))
        y_nonlam3 = float(np.linalg.norm(X[..., 4:])) if d_int > 4 else 0.0
        vR = X[(2,) * K]
        vQ = X[(3,) * K]
        nR, nQ = float(np.linalg.norm(vR)), float(np.linalg.norm(vQ))
        r21_R = abs(vR[2] / vR[1]) if abs(vR[1]) > 1e-15 else np.nan
        r21_Q = abs(vQ[2] / vQ[1]) if abs(vQ[1]) > 1e-15 else np.nan
        gs = r21_Q / r21_R if (not np.isnan(r21_R) and r21_R > 0) else np.nan
        return y_lam3, y_nonlam3, nQ / max(nR, 1e-15), gs

    # [2] 厳密閉包での物質存在上限壁 κ_wall(K) 二分探索 (K = 1..5)
    log("\n[2] Exact zero-leak closure audit: kappa_wall(K) & R/Q hierarchy split (300 steps for wall, 150 for ref):")
    log(f"   {'K':>2s} | {'kappa_wall(K)':>14s} | {'k=0.4832: |Y_L3|':>16s} | {'|non-L3|':>10s} | {'|Q|/|R|':>9s} | {'(y2/y1)_Q/(y2/y1)_R':>20s}")
    log("   " + "-" * 86)
    for K in (1, 2, 3, 4, 5):
        lo, hi = 0.50, 0.76
        for _ in range(11):
            mid = 0.5 * (lo + hi)
            yt, _, _, _ = run_1step_exact(K, mid, n_steps=300)
            if yt > 0.1:
                lo = mid
            else:
                hi = mid
        kw = 0.5 * (lo + hi)
        yl3, ynl3, qr, gs = run_1step_exact(K, 0.4832, n_steps=150)
        log(f"   {K:2d} | {kw:14.5f} | {yl3:16.6f} | {ynl3:10.3e} | {qr:9.5f} | {gs:20.6f}")

    # [3] Part XI クォーク κ_q = 0.6408 での厳密閉包検算
    log("\n[3] Exact zero-leak closure at Part XI quark kappa_q = 0.6408 (150 steps):")
    for K in (1, 2, 3, 4, 5):
        yl3, ynl3, qr, gs = run_1step_exact(K, 0.6408, n_steps=150)
        log(f"   K={K}: |Y_L3|={yl3:.6f}, |non-L3|={ynl3:.3e}, |Q|/|R|={qr:.5f}, (y2/y1)_Q/(y2/y1)_R={gs:.6f}")

    log(f"\nElapsed: {time.time() - t0:.2f} s")
    with open(OUT, "w", encoding="utf-8") as f:
        f.write("\n".join(_lines) + "\n")
    log(f"Saved to {OUT}")


if __name__ == "__main__":
    main()
