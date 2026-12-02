#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
検証 U：真空 H = O_8 ⊗ U* 上における
「電子 e_L (Q=-1)・ニュートリノ nu_L (Q=0)・ダウンクォーク d^c (Q=+1/3)」と
「光子 gamma (U(1)_em)・Z ボソン・グルーオン」の異種 2 体結合頂点
    B_H(P_f, P_boson)
の厳密計算と、無次元電磁結合 g_em の直接読出し。

乱数なし・新規割り算なし。54D 直接計算 + O_8 厳密 6 項因数分解を使用。
"""
import time
import numpy as np

from bm_product_algebra_tables_v0 import make_mult_table
import hexagon_exp6_54d_kappa_v0 as m54
from tri_loop_42d_sm_matrix_map_v0 import build_sm_generators, real10
from tri_loop_o8_multishell_dynamics_v0 import sandwich_8d

OUT = "results/tri_loop_electron_photon_2body_readout_v0.txt"
_lines = []


def log(s=""):
    print(s, flush=True)
    _lines.append(str(s))


def B_2body_54(H, P1, P2):
    """6 項の異種 2 体頂点 B_H(P1, P2) = sum_{pi in S_3} sandwich(pi(H, P1, P2))."""
    return (
        m54.sandwich(H, P1, P2) + m54.sandwich(H, P2, P1)
        + m54.sandwich(P1, H, P2) + m54.sandwich(P2, H, P1)
        + m54.sandwich(P1, P2, H) + m54.sandwich(P2, P1, H)
    )


def main():
    t0 = time.time()
    log("=" * 98)
    log("Verification U: Electron-Photon heterogeneous 2-body vertex B_H(P_f, P_gamma) & g_em readout")
    log("=" * 98)

    # 1. SM 基底で 54D 結晶 U* を構築 (0..7 su3, 8..10 su2 [10=T3], 11=Y_GUT, 12..23 XY)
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
    lam_U = float(np.vdot(m54.tri(U_star), U_star))
    log(f"   U* check: lam_U = {lam_U:.10f} (= 1/162 = {1/162:.10f})")

    # 2. 電磁荷生成子 T_gamma = sqrt(3/8)*T3 + sqrt(5/8)*Y_GUT と直交 T_Z の確認
    #    gens[10] = T3 = diag(0,0,0, i/2, -i/2)
    #    gens[11] = Y_GUT = i * sqrt(3/5) * diag(1/3, 1/3, 1/3, -1/2, -1/2)
    #    Q_em = T3 + sqrt(5/3) Y_GUT = i * diag(+1/3, +1/3, +1/3, 0, -1)
    #    => T_gamma = sqrt(3/8) * gens[10] + sqrt(5/8) * gens[11] = i * sqrt(3/8) * diag(1/3, 1/3, 1/3, 0, -1)
    s38, c38 = np.sqrt(3.0 / 8.0), np.sqrt(5.0 / 8.0)
    T_gam_mat = s38 * gens[10] + c38 * gens[11]
    T_Z_mat = c38 * gens[10] - s38 * gens[11]
    q_diag = np.diag(T_gam_mat / (1j * s38)).real
    log(f"   Q_em eigenvalues on 5-plet (d^c_1, d^c_2, d^c_3, nu_L, e_L): {np.round(q_diag, 6)}")

    # 3. 54D 上でのゲージボソン摂動（U* のうち該当ボソン軸が関わる成分を抽出・単位ノルム化）
    #    P_gamma: 軸ベクトル v_gam = s38 * e_10 + c38 * e_11 に沿った U* の射影
    def gauge_mode(vec24):
        v = np.zeros(54)
        v[:24] = vec24 / np.linalg.norm(vec24)
        # U* のうち少なくとも 1 脚が v 方向にある成分（または純粋に v 軸との縮約・再埋込）
        # 最も自然な定義：ゲージ軸回転で v 方向にだけ重み 1 を掛けたプローブ
        #   P_v[i,j,k] = v_i (v·U)[j,k] + v_j (v·U)[i,k] + v_k (v·U)[i,j]  (重複なし: v は単一軸なので)
        # 確認: U* は反対称 Λ^3 なので 2 脚以上が同じ 1D 軸 v に乗ることはゼロ！
        # よって P_v は厳密に Λ^3 に属し、v 軸を含む全項の総和になる！
        p1 = np.einsum("a,ajk->jk", v, U_star)
        P = np.einsum("i,jk->ijk", v, p1) + np.einsum("j,ik->ijk", v, np.einsum("a,iak->ik", v, U_star)) + np.einsum("k,ij->ijk", v, np.einsum("a,ija->ij", v, U_star))
        return P / np.linalg.norm(P)

    v_gam = np.zeros(24); v_gam[10] = s38; v_gam[11] = c38
    v_Z = np.zeros(24); v_Z[10] = c38; v_Z[11] = -s38
    v_glu = np.zeros(24); v_glu[0] = 1.0  # su(3) の 1 本のグルーオン
    v_W = np.zeros(24); v_W[8] = 1.0      # su(2) の W ボソン

    P_bosons = {
        "photon (Q_em)": gauge_mode(v_gam),
        "Z boson": gauge_mode(v_Z),
        "gluon (su3)": gauge_mode(v_glu),
        "W boson (su2)": gauge_mode(v_W),
    }

    # 4. 第 1 世代 (cp=0, offset=24) の各フェルミオン成分（実 2D ブロック: Re=o+idx, Im=o+5+idx）
    #    idx=0: d^c_1 (Q=+1/3), idx=3: nu_L (Q=0), idx=4: e_L (Q=-1)
    def fermion_mode(idx_5):
        o = 24
        sub = {o + idx_5, o + 5 + idx_5}
        # U* のうち、このフェルミオンの 2D ブロックのみを含む物質結合項（a, f, f）
        P = np.zeros((54, 54, 54))
        for i in sub:
            for j in sub:
                P[:24, i, j] = U_star[:24, i, j]
                P[i, j, :24] = U_star[i, j, :24]
                P[i, :24, j] = U_star[i, :24, j]
        return P / np.linalg.norm(P)

    P_fermions = {
        "e_L  (Q=-1)  ": fermion_mode(4),
        "nu_L (Q=0)   ": fermion_mode(3),
        "d^c  (Q=+1/3)": fermion_mode(0),
    }

    # [1] 54D 内部空間での異種 2 体頂点 B_{U*}(P_f, P_boson) の厳密計測！
    log("\n[1] Internal 54D heterogeneous 2-body vertex B_{U*}(P_f, P_boson) (normalized by lam_U = 1/162):")
    log(f"   {'Fermion f':>14s} | {'Boson b':>14s} | {'||B||/lam':>10s} | {'<B, P_f>/lam':>13s} | {'<B, P_b>/lam':>13s} | {'<B, U*>/lam':>12s} | {'||B||/||DTri[P_f]||':>19s}")
    log("   " + "-" * 106)
    for fnm, Pf in P_fermions.items():
        n_d1 = float(np.linalg.norm(m54.dtri(U_star, Pf)))
        for bnm, Pb in P_bosons.items():
            B = B_2body_54(U_star, Pf, Pb)
            nB = float(np.linalg.norm(B)) / lam_U
            c_f = float(np.vdot(B, Pf)) / lam_U
            c_b = float(np.vdot(B, Pb)) / lam_U
            c_u = float(np.vdot(B, U_star)) / lam_U
            g_ratio = float(np.linalg.norm(B)) / n_d1
            log(f"   {fnm:>14s} | {bnm:>14s} | {nB:10.5f} | {c_f:+13.6f} | {c_b:+13.6f} | {c_u:+12.6f} | {g_ratio:19.6f}")

    # [2] 光子結合だけの精密比較：e_L (Q=-1) vs d^c (Q=+1/3) vs nu_L (Q=0)
    #     さらに「純粋に光子軸 v_gam のゲージ-物質項（P_gamma_matter）」と「光子-X/Y ゲージ項（P_gamma_XY）」を分離して見る！
    log("\n[2] Exact charge-proportionality check for photon P_gamma (e_L vs d^c vs nu_L):")
    # P_gamma のうち、純ゲージ部 (:24, :24, :24) と物質結合部（それ以外）を分離
    P_gam = P_bosons["photon (Q_em)"]
    P_gam_g = np.zeros((54, 54, 54)); P_gam_g[:24, :24, :24] = P_gam[:24, :24, :24]
    P_gam_m = P_gam - P_gam_g
    P_gam_g = P_gam_g / np.linalg.norm(P_gam_g)
    P_gam_m = P_gam_m / np.linalg.norm(P_gam_m)

    for label_p, Pb in [("P_gamma (full)", P_gam), ("P_gamma (gauge XY only)", P_gam_g), ("P_gamma (matter only)", P_gam_m)]:
        log(f"   --- {label_p} ---")
        vals = {}
        for fnm, Pf in P_fermions.items():
            B = B_2body_54(U_star, Pf, Pb)
            c_f = float(np.vdot(B, Pf)) / lam_U
            nB = float(np.linalg.norm(B)) / lam_U
            vals[fnm] = (c_f, nB)
            log(f"     {fnm}: <B, P_f>/lam = {c_f:+12.6f},  ||B||/lam = {nB:10.6f}")
        cf_e, nb_e = vals["e_L  (Q=-1)  "]
        cf_d, nb_d = vals["d^c  (Q=+1/3)"]
        cf_n, nb_n = vals["nu_L (Q=0)   "]
        log(f"     Ratio <B, P_f>:  e_L / d^c = {cf_e / cf_d if abs(cf_d)>1e-12 else np.nan:.6f},  nu_L / e_L = {cf_n / cf_e if abs(cf_e)>1e-12 else np.nan:.6f}")

    # [3] 外部 O_8（1 軸 R = 電子側、3 軸 Q = 光子側）と内部 54D U* の直積 2 体頂点 B_{O_8 ⊗ U*}(e_R ⊗ P_e, e_Q ⊗ P_gamma)
    #     厳密 6 項テンソル積因数分解！
    O8_raw = np.array(make_mult_table(8), dtype=np.float64)
    O8 = O8_raw / np.linalg.norm(O8_raw)
    eR = np.zeros((8, 8, 8)); eR[:, 4, :] = O8_raw[:, 4, :]; eR /= np.linalg.norm(eR)
    eQ = np.zeros((8, 8, 8))
    for j in (5, 6, 7):
        eQ[:, j, :] = O8_raw[:, j, :]
    eQ /= np.linalg.norm(eQ)

    def six_pieces(H, P1, P2):
        return [
            m54.sandwich(H, P1, P2), m54.sandwich(H, P2, P1),
            m54.sandwich(P1, H, P2), m54.sandwich(P2, H, P1),
            m54.sandwich(P1, P2, H), m54.sandwich(P2, P1, H),
        ]

    def six_pieces_8(H, P1, P2):
        return [
            sandwich_8d(H, P1, P2), sandwich_8d(H, P2, P1),
            sandwich_8d(P1, H, P2), sandwich_8d(P2, H, P1),
            sandwich_8d(P1, P2, H), sandwich_8d(P2, P1, H),
        ]

    n_tri_O8 = float(np.linalg.norm(m54.tri(O8)))  # 3/32
    ext_6 = six_pieces_8(O8, eR, eQ)
    G_ext6 = np.array([[float(np.vdot(ext_6[a], ext_6[b])) for b in range(6)] for a in range(6)]) / (n_tri_O8 ** 2)

    # 1 体伝播 DTri_{O_8}[eR] の 3 項グラム行列
    def three_pieces_8(H, P):
        return [sandwich_8d(H, H, P), sandwich_8d(H, P, H), sandwich_8d(P, H, H)]
    def three_pieces_54(H, P):
        return [m54.sandwich(H, H, P), m54.sandwich(H, P, H), m54.sandwich(P, H, H)]

    ext_3 = three_pieces_8(O8, eR)
    G_ext3 = np.array([[float(np.vdot(ext_3[a], ext_3[b])) for b in range(3)] for a in range(3)]) / (n_tri_O8 ** 2)

    log("\n[3] Coupled external-internal heterogenous 2-body vertex B_{O_8^{⊗K} ⊗ U*}(e_R^{⊗K} ⊗ P_f, e_Q^{⊗K} ⊗ P_gamma):")
    log("    Comparing K = 1, 2, 3, 12, 24 with 3D spherical readout alpha_readout = g^2 / (4*pi):")
    for fnm in ("e_L  (Q=-1)  ", "d^c  (Q=+1/3)", "nu_L (Q=0)   "):
        Pf = P_fermions[fnm]
        int_6 = six_pieces(U_star, Pf, P_gam)
        G_int6 = np.array([[float(np.vdot(int_6[a], int_6[b])) for b in range(6)] for a in range(6)]) / (lam_U ** 2)
        int_3 = three_pieces_54(U_star, Pf)
        G_int3 = np.array([[float(np.vdot(int_3[a], int_3[b])) for b in range(3)] for a in range(3)]) / (lam_U ** 2)
        # 2体/1体比 g(K) = ||B_{H^(K)}(e_R^{⊗K}⊗P_f, e_Q^{⊗K}⊗P_gam)|| / ||DTri_{H^(K)}[e_R^{⊗K}⊗P_f]||
        # および <B, e_R^{⊗K}⊗P_f> 射影版
        vals_str = []
        for K in (1, 2, 3, 12, 24):
            n2_sq = float(np.sum((G_ext6 ** K) * G_int6))
            n1_sq = float(np.sum((G_ext3 ** K) * G_int3))
            gK = np.sqrt(max(0.0, n2_sq) / max(1e-300, n1_sq))
            aK = (gK ** 2) / (4.0 * np.pi)
            vals_str.append(f"K={K}: g={gK:.4f} (g^2/4pi=1/{1/aK:.1f})" if aK > 1e-12 else f"K={K}: g={gK:.4e}")
        log(f"   {fnm}: " + " | ".join(vals_str))

    log(f"\nElapsed: {time.time() - t0:.2f} s")
    with open(OUT, "w", encoding="utf-8") as f:
        f.write("\n".join(_lines) + "\n")
    log(f"Saved to {OUT}")


if __name__ == "__main__":
    main()
