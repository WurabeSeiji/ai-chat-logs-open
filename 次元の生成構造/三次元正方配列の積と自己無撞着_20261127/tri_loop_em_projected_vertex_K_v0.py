#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
検証 W：電子×光子 異種 2 体頂点の「電子チャンネル射影（真の QED 頂点 <B(P_f, P_gamma), P_f>）」
および「光子チャンネル射影 <B(P_f, P_gamma), P_gamma>」の厳密 K-スケーリング（K = 1..24）。

検証 U では ||B||（全出力ノルム）を使ったが、物理的な結合定数は
入力粒子 P_f 自身へ戻ってくる射影係数 <B_H(P_f, P_gamma), P_f> / <DTri_H[P_f], P_f>（または / ||DTri||）
で測られる。これを O_8^{⊗K} ⊗ U* で厳密 6 項因数分解により計算する。

乱数なし・新規割り算なし。
"""
import time
import numpy as np

from bm_product_algebra_tables_v0 import make_mult_table
import hexagon_exp6_54d_kappa_v0 as m54
from tri_loop_42d_sm_matrix_map_v0 import build_sm_generators, real10
from tri_loop_4forces_2body_Kscaling_v0 import six_pieces_8, six_pieces_54, three_pieces_8, three_pieces_54, gram

OUT = "results/tri_loop_em_projected_vertex_K_v0.txt"
_lines = []


def log(s=""):
    print(s, flush=True)
    _lines.append(str(s))


def main():
    t0 = time.time()
    log("=" * 98)
    log("Verification W: Exact projected QED vertex <B(P_f, P_gamma), P_f> on H^(K) = O_8^{⊗K} ⊗ U*")
    log("=" * 98)

    O8_raw = np.array(make_mult_table(8), dtype=np.float64)
    O8 = O8_raw / np.linalg.norm(O8_raw)
    n_tri_O8 = float(np.linalg.norm(m54.tri(O8)))  # 3/32

    eR = np.zeros((8, 8, 8)); eR[:, 4, :] = O8_raw[:, 4, :]; eR /= np.linalg.norm(eR)
    eQ = np.zeros((8, 8, 8))
    for j in (5, 6, 7):
        eQ[:, j, :] = O8_raw[:, j, :]
    eQ /= np.linalg.norm(eQ)

    # 外部 6 項それぞれの eR への内積と eQ への内積（割る n_tri_O8）
    ext6 = six_pieces_8(O8, eR, eQ)
    proj_ext_R = np.array([float(np.vdot(p, eR)) / n_tri_O8 for p in ext6])
    proj_ext_Q = np.array([float(np.vdot(p, eQ)) / n_tri_O8 for p in ext6])
    ext3 = three_pieces_8(O8, eR)
    proj_ext_1b_R = np.array([float(np.vdot(p, eR)) / n_tri_O8 for p in ext3])
    G_ext3 = gram(ext3, n_tri_O8 ** 2)

    log("\n[1] External O_8 6-piece projections onto e_R and e_Q (normalized by ||Tri(O_8)|| = 3/32):")
    log("    <ext6_a, e_R> / (3/32) = " + ", ".join(f"{v:+.6f}" for v in proj_ext_R))
    log("    <ext6_a, e_Q> / (3/32) = " + ", ".join(f"{v:+.6f}" for v in proj_ext_Q))
    log("    <ext3_a, e_R> / (3/32) = " + ", ".join(f"{v:+.6f}" for v in proj_ext_1b_R))

    # 内部 54D U*
    gens = build_sm_generators()
    f24 = np.zeros((24, 24, 24))
    for a in range(24):
        for b in range(24):
            C = gens[a] @ gens[b] - gens[b] @ gens[a]
            for c in range(24):
                f24[a, b, c] = -2.0 * np.real(np.trace(C @ gens[c]))
    R10 = [real10(g) for g in gens]
    T_star = np.zeros((54, 54, 54))
    T_star[:24, :24, :24] = -0.6 * f24
    for cp in range(3):
        o = 24 + 10 * cp
        for a in range(24):
            M = -R10[a]
            T_star[a, o:o+10, o:o+10] = M
            T_star[o:o+10, o:o+10, a] = M
            T_star[o:o+10, a, o:o+10] = -M
    U_star = T_star / np.linalg.norm(T_star)
    lam_U = 1.0 / 162.0

    s38, c38 = np.sqrt(3.0 / 8.0), np.sqrt(5.0 / 8.0)
    v_gam = np.zeros(24); v_gam[10] = s38; v_gam[11] = c38
    v = np.zeros(54); v[:24] = v_gam
    P_gam = (
        np.einsum("i,jk->ijk", v, np.einsum("a,ajk->jk", v, U_star))
        + np.einsum("j,ik->ijk", v, np.einsum("a,iak->ik", v, U_star))
        + np.einsum("k,ij->ijk", v, np.einsum("a,ija->ij", v, U_star))
    )
    P_gam /= np.linalg.norm(P_gam)

    def fermion_mode(idx_5):
        o = 24
        sub = {o + idx_5, o + 5 + idx_5}
        P = np.zeros((54, 54, 54))
        for i in sub:
            for j in sub:
                P[:24, i, j] = U_star[:24, i, j]
                P[i, j, :24] = U_star[i, j, :24]
                P[i, :24, j] = U_star[i, :24, j]
        return P / np.linalg.norm(P)

    P_e = fermion_mode(4)
    P_d = fermion_mode(0)
    P_nu = fermion_mode(3)

    # [2] 電子チャンネル射影 g_proj(K) = |<B, eR^K ⊗ P_f>| / |<DTri[eR^K ⊗ P_f], eR^K ⊗ P_f>|
    #     および / ||DTri|| の両方を K = 1..20 で計算！
    log("\n[2] Exact electron-channel projected vertex <B(eR^K ⊗ P_f, eQ^K ⊗ P_gamma), eR^K ⊗ P_f>:")
    for fnm, Pf in [("e_L (Q=-1)", P_e), ("d^c (Q=+1/3)", P_d), ("nu_L (Q=0)", P_nu)]:
        int6 = six_pieces_54(U_star, Pf, P_gam)
        proj_int_f = np.array([float(np.vdot(p, Pf)) / lam_U for p in int6])
        int3 = three_pieces_54(U_star, Pf)
        proj_int_1b = np.array([float(np.vdot(p, Pf)) / lam_U for p in int3])
        G_int3 = gram(int3, lam_U ** 2)

        log(f"\n   --- {fnm} ---")
        log(f"   <int6_a, P_f>/lam = " + ", ".join(f"{v:+.5f}" for v in proj_int_f))
        log(f"   {'K':>3s} | {'<B, f>/lam_tot':>15s} | {'<DTri, f>/lam_tot':>17s} | {'g_diag = |<B,f>/<D,f>|':>22s} | {'alpha_diag = g^2/4pi':>20s} | {'g_norm = |<B,f>|/||D||':>22s}")
        log("   " + "-" * 108)
        for K in (1, 2, 3, 4, 5, 6, 8, 10, 12, 16):
            num = float(np.sum((proj_ext_R ** K) * proj_int_f))
            den_diag = float(np.sum((proj_ext_1b_R ** K) * proj_int_1b))
            den_norm = np.sqrt(max(0.0, float(np.sum((G_ext3 ** K) * G_int3))))
            g_d = abs(num / den_diag) if abs(den_diag) > 1e-30 else 0.0
            g_n = abs(num / den_norm) if den_norm > 1e-30 else 0.0
            a_d = (g_d ** 2) / (4.0 * np.pi)
            a_str = f"1/{1/a_d:.2f}" if 0 < a_d < 1.0 else (f"{a_d:.4e}" if a_d > 0 else "0")
            log(f"   {K:3d} | {num:+15.6e} | {den_diag:+17.6e} | {g_d:22.6e} | {a_str:>20s} | {g_n:22.6e}")

    log(f"\nElapsed: {time.time() - t0:.2f} s")
    with open(OUT, "w", encoding="utf-8") as f:
        f.write("\n".join(_lines) + "\n")
    log(f"Saved to {OUT}")


if __name__ == "__main__":
    main()
