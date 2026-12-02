#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
検証 L：外部多殻 O_8^{⊗K} の (t, xyz, R, Q) 4 ブロック厳密閉包上での
K = 1, 2, 3 厳密動的緩和 G_κ（κ ∈ [0.10, 0.95]、特に 0.7 前後ウィンドウ）の計測：
  (1) 1 層 O_8 の 64 個の順序付きサンドイッチ S(P_a, P_b, P_c) の 4D 完全閉包確認と構造テンソル C_{abc}^d
  (2) K = 1, 2, 3 における O_8^{⊗K} 真空の接空間スペクトル・安定窓 κ_c(K)
  (3) 同時摂動 O_8^{⊗K} + eps*(e_R^{⊗K} + e_Q^{⊗K}) の動的進化における
      R 先行凝縮・臨界振幅 eps_c(K, kappa)・凝縮前後の Q/R 比の計測。

乱数なし・新規割り算なし。
"""
import time
from fractions import Fraction
import numpy as np

from bm_product_algebra_tables_v0 import make_mult_table
import hexagon_exp6_54d_kappa_v0 as m54

OUT = "results/tri_loop_o8_multishell_dynamics_v0.txt"
_lines = []


def log(s=""):
    print(s, flush=True)
    _lines.append(str(s))


def sandwich_8d(A, B, C):
    Am, Bm, Cm = (X.transpose(1, 0, 2) for X in (A, B, C))
    BC = np.matmul(Bm[:, None], Cm[None, :])
    out = np.einsum("pil,jplk->jik", Am, BC, optimize=True)
    return out.transpose(1, 0, 2)


def main():
    t0 = time.time()
    log("=" * 98)
    log("Verification L: Exact K-shell O_8^{⊗K} dynamics on (t, xyz, R, Q) 4-block closure (K=1,2,3)")
    log("=" * 98)

    O8_raw = np.array(make_mult_table(8), dtype=np.float64)
    # 4 つの直交スライス基底（単位ノルム e_0=t, e_1=xyz, e_2=R, e_3=Q）
    groups = [[0], [1, 2, 3], [4], [5, 6, 7]]
    names4 = ["t", "xyz", "R", "Q"]
    # 注意: O8 = sqrt(8) e_t + sqrt(24) e_xyz + sqrt(8) e_R + sqrt(24) e_Q
    # 単位ノルム基底 e_a で表すと ||x||_2 == ||T(x)||_F が厳密に成り立つ！
    E4 = []
    for g in groups:
        P = np.zeros((8, 8, 8), dtype=np.float64)
        for j in g:
            P[:, j, :] = O8_raw[:, j, :]
        E4.append(P / np.linalg.norm(P))

    # [1] 64 個の順序付きサンドイッチ S(e_a, e_b, e_c) の 4D 完全閉包検算と構造テンソル C[a, b, c, d]
    C4 = np.zeros((4, 4, 4, 4), dtype=np.float64)
    max_leak = 0.0
    for a in range(4):
        for b in range(4):
            for c in range(4):
                S = sandwich_8d(E4[a], E4[b], E4[c])
                coeffs = np.array([float(np.vdot(S, E4[d])) for d in range(4)])
                rec = sum(coeffs[d] * E4[d] for d in range(4))
                nS = float(np.linalg.norm(S))
                if nS > 1e-14:
                    lk = float(np.linalg.norm(S - rec) / nS)
                    max_leak = max(max_leak, lk)
                C4[a, b, c, :] = coeffs

    log(f"\n[1] 64 ordered sandwiches S(e_a, e_b, e_c) on 4D orthonormal basis (t, xyz, R, Q):")
    log(f"    max closure leak across all 64 triples = {max_leak:.3e}")

    # 1 層 O_8 単位ベクトル u_O8 = (1, sqrt(3), 1, sqrt(3)) / sqrt(8)
    u1 = np.array([1.0, np.sqrt(3.0), 1.0, np.sqrt(3.0)]) / np.sqrt(8.0)

    def tri_K(x, K):
        """
        x: shape (4,)*K の直交基底係数テンソル (||x||_2 == ||T||_F)
        戻り値: Tri(T) の係数テンソル (shape (4,)*K)
        各殻 m=1..K で独立に C4[a_m, b_m, c_m, d_m] を縮約する（K=1: 4, K=2: 16, K=3: 64）。
        """
        if K == 1:
            return np.einsum("a,b,c,abcd->d", x, x, x, C4)
        elif K == 2:
            # 順次縮約で高速化: O(4^5)
            # sum_{a1,b1,c1,a2,b2,c2} x[a1,a2] x[b1,b2] x[c1,c2] C[a1,b1,c1,d1] C[a2,b2,c2,d2]
            # Step 1: contract a1,a2? Better: flatten or contract index by index:
            # T1[b1,c1,d1,a2] = sum_{a1} x[a1,a2] C[a1,b1,c1,d1]  (4^4)
            T1 = np.einsum("ai,abcd->bcdi", x, C4)
            # T2[c1,d1,a2,b2] = sum_{b1} x[b1,b2] T1[b1,c1,d1,a2] (4^4)
            T2 = np.einsum("bj,bcdi->cdij", x, T1)
            # T3[d1,a2,b2,c2] = sum_{c1} x[c1,c2] T2[c1,d1,a2,b2] (4^4)
            T3 = np.einsum("ck,cdij->dijk", x, T2)
            # out[d1,d2] = sum_{a2,b2,c2} T3[d1,a2,b2,c2] C[a2,b2,c2,d2]
            return np.einsum("dijk,ijkl->dl", T3, C4)
        elif K == 3:
            # K=3: まず C4 を (64, 4) とせず、逐次縮約！
            # x: (4,4,4)
            # Contract slot 0:
            # T1[b0,c0,d0, a1,a2] = sum_{a0} x[a0,a1,a2] C[a0,b0,c0,d0]  -> (4,4,4,4,4) = 1024
            T1 = np.einsum("aij,abcd->bcdij", x, C4)
            # T2[c0,d0, a1,a2, b1,b2] = sum_{b0} x[b0,b1,b2] T1[b0,c0,d0,a1,a2] -> 4^6 = 4096
            T2 = np.einsum("bkl,bcdij->cdijkl", x, T1)
            # T3[d0, a1,a2, b1,b2, c1,c2] = sum_{c0} x[c0,c1,c2] T2[c0,d0,a1,a2,b1,b2] -> 4^7 = 16384
            T3 = np.einsum("cmn,cdijkl->dijklmn", x, T2)
            # Contract slot 1 (i, k, m -> d1):
            # T4[d0, d1, a2, b2, c2] = sum_{i,k,m} T3[d0, i,a2, k,b2, m,c2] C[i,k,m,d1] -> 4^5 = 1024
            T4 = np.einsum("dijklmn,ikme->dejln", T3, C4)
            # Contract slot 2 (j, l, n -> d2):
            return np.einsum("dejln,jlnf->def", T4, C4)
        else:
            raise ValueError("K must be 1, 2, or 3")

    # 検算: K=1 の直接 8D Tri との一致、および K=2 のテンソル積恒等式 Tri(u1⊗u1) = Tri(u1)⊗Tri(u1)
    tr1_c = tri_K(u1, 1)
    tr1_dir = m54.tri(sum(u1[a] * E4[a] for a in range(4)))
    tr1_dir_c = np.array([float(np.vdot(tr1_dir, E4[a])) for a in range(4)])
    err_k1 = float(np.linalg.norm(tr1_c - tr1_dir_c))
    u2 = np.outer(u1, u1)
    err_k2 = float(np.linalg.norm(tri_K(u2, 2) - np.outer(tr1_c, tr1_c)))
    u3 = np.einsum("i,j,k->ijk", u1, u1, u1)
    err_k3 = float(np.linalg.norm(tri_K(u3, 3) - np.einsum("i,j,k->ijk", tr1_c, tr1_c, tr1_c)))
    log(f"    Self-check tri_K: K=1 err={err_k1:.2e}, K=2 err={err_k2:.2e}, K=3 err={err_k3:.2e}")

    # [2] K = 1, 2, 3 における O_8^{⊗K} の厳密接空間スペクトル（F(T) = Tri(T)/||Tri(T)|| のヤコビアン）
    # 注意: O_8 は Tri(O_8) = (3/32) * O_8_flipped (符号反転！ t は +, 虚部 7 軸は - の周期 2 振動！)
    # 確認: tr1_c / u1 を表示！
    log(f"\n[2] 1-step Tri(u_O8) / u_O8 on (t, xyz, R, Q): " + ", ".join(f"{names4[i]}:{tr1_c[i]/u1[i]:+.6f}" for i in range(4)))
    log("    (O_8 is a period-2 orbit: t keeps +3/32, imaginary {xyz, R, Q} flip sign -3/32!)")
    log("    Therefore we compute the exact 2-step F^2 tangent spectrum AND the G_kappa stability window!")

    for K in (1, 2, 3):
        uK = u1.copy()
        for _ in range(K - 1):
            uK = np.multiply.outer(uK, u1)
        dim = 4 ** K
        u_flat = uK.ravel()

        def F_step(v_flat):
            v = v_flat.reshape((4,) * K)
            tv = tri_K(v, K).ravel()
            return tv / np.linalg.norm(tv)

        # F^2 の接空間ヤコビアン (u_O8 は F^2 の厳密固定点！)
        f2_u = F_step(F_step(u_flat))
        fp2_err = float(np.linalg.norm(f2_u - u_flat))
        eps_d = 1e-7
        J = np.zeros((dim, dim))
        for j in range(dim):
            dv = np.zeros(dim); dv[j] = eps_d
            df = (F_step(F_step(u_flat + dv)) - F_step(F_step(u_flat - dv))) / (2.0 * eps_d)
            df = df - np.dot(df, u_flat) * u_flat
            J[:, j] = df
        U_s, _, _ = np.linalg.svd(u_flat.reshape(-1, 1), full_matrices=True)
        Bt = U_s[:, 1:]
        Jt = Bt.T @ J @ Bt
        evs = np.sort(np.linalg.eigvals(Jt).real)
        # 固有値分布の要約
        uniq = []
        for e in evs:
            if not uniq or abs(e - uniq[-1][0]) > 1e-4:
                uniq.append([e, 1])
            else:
                uniq[-1][1] += 1
        u_str = ", ".join(f"{v:+.5f}(x{cnt})" for v, cnt in uniq)
        log(f"   K={K} (dim={dim:2d}, F^2 fp_err={fp2_err:.1e}): F^2 tangent mu = [{u_str}]")

    # [3] G_kappa（符号揃え規約 A: (1-kappa) T + kappa * sgn * Tri(T)/||Tri(T)||）の動的相図！
    #     注意: O_8 では <Tri(O_8), O_8> = (1/8 - 7/8)*(3/32) = -(3/4)*(3/32) < 0 なので sgn = -1。
    #     K = 1, 2, 3 で kappa ∈ [0.10, 0.90]（特に 0.60..0.75！）を走査し、
    #     初期値 u_O8^{⊗K} + eps*(e_R^{⊗K} + e_Q^{⊗K}) の 300 ステップ後の終状態と
    #     R 先行凝縮・Q/R 比・臨界窓を実測する！
    log("\n[3] Dynamical G_kappa scan (300 steps) from u_O8^{⊗K} + eps*(e_R^{⊗K} + e_Q^{⊗K}) with eps=1e-3:")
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
        log(f"   {'kappa':>6s} | {'|c_R^(K)|':>10s} | {'|c_Q^(K)|':>10s} | {'|c_Q|/|c_R|':>11s} | {'||Tri(x)||':>11s} | {'overlap(O8)':>11s} | {'final state'}")
        log("   " + "-" * 88)
        for kap in (0.10, 0.25, 0.40, 0.50, 0.60, 0.65, 0.68, 0.70, 0.72, 0.75, 0.80, 0.90, 1.00):
            x = uK + eps0 * (eRK + eQK)
            x = x / np.linalg.norm(x)
            for _ in range(300):
                tx = tri_K(x, K)
                ntx = float(np.linalg.norm(tx))
                if ntx < 1e-30:
                    break
                dot_s = float(np.sum(tx * x))
                sgn = 1.0 if dot_s >= 0 else -1.0
                xn = (1.0 - kap) * x + kap * (sgn * tx / ntx)
                x = xn / np.linalg.norm(xn)
            tx = tri_K(x, K)
            ntx = float(np.linalg.norm(tx))
            cR = abs(float(np.sum(x * eRK)))
            cQ = abs(float(np.sum(x * eQK)))
            ov = abs(float(np.sum(x * uK)))
            ratio_QR = cQ / cR if cR > 1e-12 else np.nan
            if cR > 0.99:
                st = "1-axis R CONDENSED!"
            elif cQ > 0.99:
                st = "3-axis Q condensed"
            elif ov > 0.99:
                st = "O_8 vacuum intact"
            else:
                # どの基底が支配的か
                idx_max = np.unravel_index(np.argmax(np.abs(x)), x.shape)
                dom = "*".join(names4[i] for i in idx_max)
                st = f"mixed/other (dom={dom}, max={np.max(np.abs(x)):.3f})"
            log(f"   {kap:6.2f} | {cR:10.6f} | {cQ:10.6f} | {ratio_QR:11.6f} | {ntx:11.6f} | {ov:11.6f} | {st}")

    log(f"\nElapsed: {time.time() - t0:.2f} s")
    with open(OUT, "w", encoding="utf-8") as f:
        f.write("\n".join(_lines) + "\n")
    log(f"Saved to {OUT}")


if __name__ == "__main__":
    main()
