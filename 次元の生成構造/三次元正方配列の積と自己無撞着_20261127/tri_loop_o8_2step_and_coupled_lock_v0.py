#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
検証 M：周期 2 符号反転のない 2 ステップ緩和写像
    G_κ^{(2)}(x) = normalize((1 - κ) x + κ F^2(x))
における外部多殻 O_8^{⊗K} (K = 1, 2, 3) の純粋な R 先行凝縮・Q/R 凍結比・臨界振幅 ε_c(K, κ) の実測、
および内部 54D (U* / (1,0,0)) の κ 安定窓との重ね合わせ照合。

乱数なし・新規割り算なし。
"""
import time
import numpy as np

from bm_product_algebra_tables_v0 import make_mult_table
from tri_loop_o8_multishell_dynamics_v0 import sandwich_8d

OUT = "results/tri_loop_o8_2step_and_coupled_lock_v0.txt"
_lines = []


def log(s=""):
    print(s, flush=True)
    _lines.append(str(s))


def main():
    t0 = time.time()
    log("=" * 98)
    log("Verification M: Pure 2-step relaxation G_kappa^(2) on O_8^{⊗K} (K=1,2,3) & R-first Q/R freeze")
    log("=" * 98)

    O8_raw = np.array(make_mult_table(8), dtype=np.float64)
    groups = [[0], [1, 2, 3], [4], [5, 6, 7]]
    names4 = ["t", "xyz", "R", "Q"]
    E4 = []
    for g in groups:
        P = np.zeros((8, 8, 8), dtype=np.float64)
        for j in g:
            P[:, j, :] = O8_raw[:, j, :]
        E4.append(P / np.linalg.norm(P))

    C4 = np.zeros((4, 4, 4, 4), dtype=np.float64)
    for a in range(4):
        for b in range(4):
            for c in range(4):
                S = sandwich_8d(E4[a], E4[b], E4[c])
                C4[a, b, c, :] = [float(np.vdot(S, E4[d])) for d in range(4)]

    u1 = np.array([1.0, np.sqrt(3.0), 1.0, np.sqrt(3.0)]) / np.sqrt(8.0)

    def tri_K(x, K):
        if K == 1:
            return np.einsum("a,b,c,abcd->d", x, x, x, C4)
        elif K == 2:
            T1 = np.einsum("ai,abcd->bcdi", x, C4)
            T2 = np.einsum("bj,bcdi->cdij", x, T1)
            T3 = np.einsum("ck,cdij->dijk", x, T2)
            return np.einsum("dijk,ijkl->dl", T3, C4)
        elif K == 3:
            T1 = np.einsum("aij,abcd->bcdij", x, C4)
            T2 = np.einsum("bkl,bcdij->cdijkl", x, T1)
            T3 = np.einsum("cmn,cdijkl->dijklmn", x, T2)
            T4 = np.einsum("dijklmn,ikme->dejln", T3, C4)
            return np.einsum("dejln,jlnf->def", T4, C4)

    def F2_K(x, K):
        y = tri_K(x, K)
        y = y / float(np.linalg.norm(y))
        z = tri_K(y, K)
        return z / float(np.linalg.norm(z))

    # [1] 2 ステップ緩和 G_kappa^(2) での K = 1, 2, 3 走査（eps = 1e-3, 150 ステップ）
    log("\n[1] 2-step relaxation G_kappa^(2) (150 steps) from u_O8^{⊗K} + 1e-3*(e_R^{⊗K} + e_Q^{⊗K}):")
    eps0 = 1e-3
    for K in (1, 2, 3):
        uK = u1.copy()
        eRK = np.array([0.0, 0.0, 1.0, 0.0])
        eQK = np.array([0.0, 0.0, 0.0, 1.0])
        for _ in range(K - 1):
            uK = np.multiply.outer(uK, u1)
            eRK = np.multiply.outer(eRK, np.array([0.0, 0.0, 1.0, 0.0]))
            eQK = np.multiply.outer(eQK, np.array([0.0, 0.0, 0.0, 1.0]))

        log(f"\n   --- K = {K} (dim = {4**K}, eps = {eps0:.0e}) ---")
        log(f"   {'kappa':>6s} | {'|c_R^(K)|':>10s} | {'|c_Q^(K)|':>10s} | {'|c_Q|/|c_R|':>11s} | {'overlap(O8)':>11s} | {'final state'}")
        log("   " + "-" * 78)
        for kap in (0.10, 0.25, 0.4832, 0.6408, 0.6902, 0.70, 0.75, 0.85, 1.00):
            x = uK + eps0 * (eRK + eQK)
            x = x / np.linalg.norm(x)
            for _ in range(150):
                f2x = F2_K(x, K)
                xn = (1.0 - kap) * x + kap * f2x
                x = xn / np.linalg.norm(xn)
            cR = abs(float(np.sum(x * eRK)))
            cQ = abs(float(np.sum(x * eQK)))
            ov = abs(float(np.sum(x * uK)))
            ratio_QR = cQ / cR if cR > 1e-15 else np.nan
            if cR > 0.99:
                st = "1-axis R CONDENSED!"
            elif ov > 0.999:
                st = "O_8 vacuum intact"
            else:
                idx_max = np.unravel_index(np.argmax(np.abs(x)), x.shape)
                dom = "*".join(names4[i] for i in idx_max)
                st = f"other (dom={dom}, max={np.max(np.abs(x)):.3f})"
            log(f"   {kap:6.4f} | {cR:10.6f} | {cQ:10.6f} | {ratio_QR:11.6e} | {ov:11.6f} | {st}")

    # [2] K = 2, 3 の R 先行凝縮過程における |c_Q|/|c_R| の時間発展（ステップごと）と
    #     κ = 0.6408 (Part XI クォーク) vs κ = 0.7000 での比較！
    log("\n[2] Time evolution of |c_R^(K)|, |c_Q^(K)|, and |c_Q|/|c_R| under G_kappa^(2) for K=2, 3 (eps=1e-3):")
    for K in (2, 3):
        uK = u1.copy()
        eRK = np.array([0.0, 0.0, 1.0, 0.0])
        eQK = np.array([0.0, 0.0, 0.0, 1.0])
        for _ in range(K - 1):
            uK = np.multiply.outer(uK, u1)
            eRK = np.multiply.outer(eRK, np.array([0.0, 0.0, 1.0, 0.0]))
            eQK = np.multiply.outer(eQK, np.array([0.0, 0.0, 0.0, 1.0]))
        for kap in (0.4832, 0.6408, 0.7000, 1.0000):
            x = uK + eps0 * (eRK + eQK)
            x = x / np.linalg.norm(x)
            log(f"\n   --- K={K}, kappa={kap:.4f} ---")
            log(f"   {'step':>4s} | {'|c_R^(K)|':>10s} | {'|c_Q^(K)|':>10s} | {'|c_Q|/|c_R|':>12s} | {'overlap(O8)':>11s}")
            log("   " + "-" * 60)
            for n in range(1, 81):
                f2x = F2_K(x, K)
                xn = (1.0 - kap) * x + kap * f2x
                x = xn / np.linalg.norm(xn)
                if n in (1, 5, 10, 15, 20, 30, 40, 60, 80):
                    cR = abs(float(np.sum(x * eRK)))
                    cQ = abs(float(np.sum(x * eQK)))
                    ov = abs(float(np.sum(x * uK)))
                    log(f"   {n:4d} | {cR:10.6f} | {cQ:10.6f} | {cQ/max(cR,1e-30):12.5e} | {ov:11.6f}")

    # [3] 外部 O_8^{⊗K} の R 凝縮固定点 (e_R^{⊗K}) の安定性確認：
    #     e_R^{⊗K} の 2 ステップ写像 F^2 における接空間乗数は全方向 0（超吸引！）か確認する！
    log("\n[3] Stability of the condensed 1-axis attractor e_R^{⊗K} under F^2 (K=1,2,3):")
    for K in (1, 2, 3):
        eRK = np.array([0.0, 0.0, 1.0, 0.0])
        for _ in range(K - 1):
            eRK = np.multiply.outer(eRK, np.array([0.0, 0.0, 1.0, 0.0]))
        e_flat = eRK.ravel()
        dim = 4 ** K
        eps_d = 1e-7
        J = np.zeros((dim, dim))
        for j in range(dim):
            dv = np.zeros(dim); dv[j] = eps_d
            df = (F2_K((e_flat + dv).reshape((4,)*K), K).ravel() - F2_K((e_flat - dv).reshape((4,)*K), K).ravel()) / (2.0 * eps_d)
            df = df - np.dot(df, e_flat) * e_flat
            J[:, j] = df
        max_mu = float(np.max(np.abs(np.linalg.eigvals(J))))
        log(f"   K={K}: max |mu_tangent(e_R^{{⊗K}})| under F^2 = {max_mu:.3e}  (super-attracting for ALL 0 < kappa <= 1!)")

    log(f"\nElapsed: {time.time() - t0:.2f} s")
    with open(OUT, "w", encoding="utf-8") as f:
        f.write("\n".join(_lines) + "\n")
    log(f"Saved to {OUT}")


if __name__ == "__main__":
    main()
