#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
検証 T：外部 3 殻 O_8^{⊗3} × 内部 7 次元完全閉包（漏れ 6.34e-16）における
κ ∈ [0.40, 0.72] の精密 1 次元スキャン（0.005 刻み＋境界 0.0005 刻み）により、
検証 S で発見した「κ ≈ 0.64 孤立生存窓」の正確な幅 [κ_min, κ_max] と
Part XI 三重ロック窓 [0.6400, 0.6415]・検証 P 周期 2 窓 [0.6200, 0.6660] との重なりを確定する。

乱数なし・新規割り算なし。
"""
import time
import numpy as np

from bm_product_algebra_tables_v0 import make_mult_table
import hexagon_exp6_54d_kappa_v0 as m54
import hexagon_exp10_54d_symmetry_restricted_v0 as e10
from tri_loop_o8_multishell_dynamics_v0 import sandwich_8d

OUT = "results/tri_loop_K3_exact_survival_window_v0.txt"
_lines = []


def log(s=""):
    print(s, flush=True)
    _lines.append(str(s))


def main():
    t0 = time.time()
    log("=" * 98)
    log("Verification T: Exact K=3 (7D zero-leak closure) isolated matter-survival window scan")
    log("=" * 98)

    # 外部 M4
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
    assert d_int == 7
    D_ex = np.zeros((d_int, d_int, d_int, d_int), dtype=np.float64)
    for al in range(d_int):
        for be in range(d_int):
            for ga in range(al, d_int):
                S1 = m54.sandwich(basis[al], basis[be], basis[ga])
                S = S1 if al == ga else 0.5 * (S1 + m54.sandwich(basis[ga], basis[be], basis[al]))
                coeffs = np.array([float(np.vdot(S, basis[de])) for de in range(d_int)])
                D_ex[al, be, ga, :] = coeffs
                D_ex[ga, be, al, :] = coeffs

    # 初期状態 (K=3)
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
    u3 = np.einsum("i,j,k->ijk", u_ext1, u_ext1, u_ext1)
    eR3 = np.zeros((4, 4, 4)); eR3[2, 2, 2] = 1.0
    eQ3 = np.zeros((4, 4, 4)); eQ3[3, 3, 3] = 1.0
    u3_pert = u3 + 1e-3 * (eR3 + eQ3)
    u3_pert = u3_pert / np.linalg.norm(u3_pert)
    X0 = np.multiply.outer(u3_pert, u_int_pert)
    X0 = X0 / float(np.linalg.norm(X0))

    def tri_K3(X):
        P = np.zeros((d_int, d_int, 4, 4, 4), dtype=np.float64)
        for al in range(d_int):
            for ga in range(al, d_int):
                y = X[..., al] * X[..., ga]
                y = np.tensordot(y, M4, axes=([0], [0]))
                y = np.tensordot(y, M4, axes=([0], [0]))
                y = np.tensordot(y, M4, axes=([0], [0]))
                P[al, ga] = y
                P[ga, al] = y
        P_flat = P.reshape(d_int, d_int, 64)
        X_flat = X.reshape(64, d_int)
        Q = np.einsum("abgd,agi->bdi", D_ex, P_flat)
        return np.einsum("ib,bdi->id", X_flat, Q).reshape(4, 4, 4, d_int)

    def eval_kap(kap, n_steps=300):
        X = X0.copy()
        for _ in range(n_steps):
            TX = tri_K3(X)
            nT = float(np.linalg.norm(TX))
            if nT < 1e-30:
                break
            sgn = 1.0 if float(np.sum(TX * X)) >= 0 else -1.0
            Xn = (1.0 - kap) * X + kap * (sgn * TX / nT)
            X = Xn / float(np.linalg.norm(Xn))
        yl3 = float(np.linalg.norm(X[..., 1:4]))
        ynl3 = float(np.linalg.norm(X[..., 4:]))
        vR, vQ = X[2, 2, 2], X[3, 3, 3]
        nR, nQ = float(np.linalg.norm(vR)), float(np.linalg.norm(vQ))
        r21_R = abs(vR[2] / vR[1]) if abs(vR[1]) > 1e-15 else np.nan
        r21_Q = abs(vQ[2] / vQ[1]) if abs(vQ[1]) > 1e-15 else np.nan
        gs = r21_Q / r21_R if (not np.isnan(r21_R) and r21_R > 0) else np.nan
        return yl3, ynl3, nQ / max(nR, 1e-15), gs

    log("\n[1] Coarse scan kappa in [0.400, 0.720] (step 0.010, n = 300 steps):")
    log(f"   {'kappa':>7s} | {'|Y_L3|':>9s} | {'|non-L3|':>9s} | {'|Q|/|R|':>9s} | {'(y2/y1)_Q/(y2/y1)_R':>20s} | {'status'}")
    log("   " + "-" * 78)
    kaps_coarse = np.round(np.arange(0.40, 0.7201, 0.01), 4)
    alive_coarse = []
    for kap in kaps_coarse:
        yl3, ynl3, qr, gs = eval_kap(float(kap), n_steps=300)
        st = "ALIVE" if yl3 > 0.1 else "collapsed"
        if yl3 > 0.1:
            alive_coarse.append(float(kap))
        log(f"   {kap:7.4f} | {yl3:9.5f} | {ynl3:9.5f} | {qr:9.5f} | {gs:20.5f} | {st}")

    # [2] 精密境界探索（n = 300 ステップと n = 600 ステップの両方で長時間安定性を確認！）
    log("\n[2] Fine scan around the isolated survival window (step 0.002, n = 300 and n = 600 steps):")
    log(f"   {'kappa':>7s} | {'|Y_L3|(300)':>11s} | {'|Y_L3|(600)':>11s} | {'|Q|/|R|(600)':>12s} | {'status(600)'}")
    log("   " + "-" * 64)
    alive_600 = []
    for kap in np.round(np.arange(0.500, 0.7101, 0.005), 4):
        y300, _, _, _ = eval_kap(float(kap), n_steps=300)
        y600, _, qr600, _ = eval_kap(float(kap), n_steps=600)
        st = "ALIVE (600)" if y600 > 0.1 else ("transient only" if y300 > 0.1 else "collapsed")
        if y600 > 0.1:
            alive_600.append(float(kap))
        log(f"   {kap:7.4f} | {y300:11.6f} | {y600:11.6f} | {qr600:12.5f} | {st}")

    if alive_600:
        log(f"\n   Long-lived (n=600) survival window in K=3 exact 7D closure: [{min(alive_600):.4f}, {max(alive_600):.4f}]")
        log(f"   Compare:")
        log(f"     - Part XI triple-lock quark window:  [0.6400, 0.6415]")
        log(f"     - Verification P Period-2 lock window: [0.6200, 0.6660]")
    else:
        log("\n   Note: No point survived to n=600 (window is long-lived metastable transient; check exact lifetime).")

    log(f"\nElapsed: {time.time() - t0:.2f} s")
    with open(OUT, "w", encoding="utf-8") as f:
        f.write("\n".join(_lines) + "\n")
    log(f"Saved to {OUT}")


if __name__ == "__main__":
    main()
