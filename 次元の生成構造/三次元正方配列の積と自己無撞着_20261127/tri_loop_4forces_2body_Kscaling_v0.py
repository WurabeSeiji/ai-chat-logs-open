#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
検証 V：真空 H^(K) = O_8^{⊗K} ⊗ U* 上における
全外部セクター対 (α, β) ∈ {t, xyz, R, Q}^2 と内部 4 つの力（電磁 γ、弱 W/Z、強 gluon、物質どうし e-e / d-d）
の 2 体結合頂点 B_{H^(K)}(e_α^{⊗K} ⊗ P_1, e_β^{⊗K} ⊗ P_2) の厳密 K-スケーリング底と統一比較表。

乱数なし・新規割り算なし。厳密 6 項グラム行列因数分解を使用。
"""
import time
import numpy as np

from bm_product_algebra_tables_v0 import make_mult_table
import hexagon_exp6_54d_kappa_v0 as m54
from tri_loop_42d_sm_matrix_map_v0 import build_sm_generators, real10
from tri_loop_o8_multishell_dynamics_v0 import sandwich_8d

OUT = "results/tri_loop_4forces_2body_Kscaling_v0.txt"
_lines = []


def log(s=""):
    print(s, flush=True)
    _lines.append(str(s))


def six_pieces_8(H, P1, P2):
    return [
        sandwich_8d(H, P1, P2), sandwich_8d(H, P2, P1),
        sandwich_8d(P1, H, P2), sandwich_8d(P2, H, P1),
        sandwich_8d(P1, P2, H), sandwich_8d(P2, P1, H),
    ]


def six_pieces_54(H, P1, P2):
    return [
        m54.sandwich(H, P1, P2), m54.sandwich(H, P2, P1),
        m54.sandwich(P1, H, P2), m54.sandwich(P2, H, P1),
        m54.sandwich(P1, P2, H), m54.sandwich(P2, P1, H),
    ]


def three_pieces_8(H, P):
    return [sandwich_8d(H, H, P), sandwich_8d(H, P, H), sandwich_8d(P, H, H)]


def three_pieces_54(H, P):
    return [m54.sandwich(H, H, P), m54.sandwich(H, P, H), m54.sandwich(P, H, H)]


def gram(pieces, scale_sq):
    n = len(pieces)
    G = np.zeros((n, n), dtype=float)
    for a in range(n):
        for b in range(a, n):
            v = float(np.vdot(pieces[a], pieces[b])) / scale_sq
            G[a, b] = v
            G[b, a] = v
    return G


def main():
    t0 = time.time()
    log("=" * 98)
    log("Verification V: Unified 4-force 2-body vertex K-scaling table on H^(K) = O_8^{⊗K} ⊗ U*")
    log("=" * 98)

    # 1. 外部 O_8 と 4 スライス単位基底
    O8_raw = np.array(make_mult_table(8), dtype=np.float64)
    O8 = O8_raw / np.linalg.norm(O8_raw)
    n_tri_O8_sq = float(np.vdot(m54.tri(O8), m54.tri(O8)))  # (3/32)^2

    def slice_e(idxs):
        P = np.zeros((8, 8, 8))
        for j in idxs:
            P[:, j, :] = O8_raw[:, j, :]
        return P / np.linalg.norm(P)

    E_ext = {
        "t": slice_e([0]),
        "xyz": slice_e([1, 2, 3]),
        "R": slice_e([4]),
        "Q": slice_e([5, 6, 7]),
    }

    # [1] 外部 O_8 全 10 ペア (α, β) の 2 体頂点 6x6 グラム行列と漸近スケーリング底！
    log("\n[1] Exact external O_8^{⊗K} 2-body vertex scaling base b_2(α, β) for ALL 10 sector pairs (α, β):")
    log("    (Note: 1-body base b_1(α) = 1.000000 for ALL sectors; for α == β we use (1/2)B_H(P, P)!)")
    log(f"   {'Pair (α, β)':>14s} | {'max_entry(G6)':>14s} | {'asymp base b2':>14s} | {'exact value':>20s} | {'K=1 ||B||/||Tri||':>18s}")
    log("   " + "-" * 88)
    ext_names = ["t", "xyz", "R", "Q"]
    G_ext6_map = {}
    G_ext3_map = {nm: gram(three_pieces_8(O8, E_ext[nm]), n_tri_O8_sq) for nm in ext_names}
    for i in range(4):
        for j in range(i, 4):
            a, b = ext_names[i], ext_names[j]
            G6 = gram(six_pieces_8(O8, E_ext[a], E_ext[b]), n_tri_O8_sq)
            G_ext6_map[(a, b)] = G6
            G_ext6_map[(b, a)] = G6
            # K=1 でのノルム（α==β なら factor 1/2 を入れて自己反作用にするか、生 B のままか明示）
            fac = 0.5 if a == b else 1.0
            n1 = fac * np.sqrt(max(0.0, float(np.sum(G6))))
            # 漸近底は G6 の最大絶対値成分の平方根（ただし同種 α==β でも factor 1/2 は K 乗しないので底は同じ！）
            # 正確には sum(G6^K) の K=50 / K=49 の平方根で検証！
            s49 = float(np.sum(G6 ** 49))
            s50 = float(np.sum(G6 ** 50))
            base = np.sqrt(abs(s50 / s49)) if abs(s49) > 1e-300 else 0.0
            # 代数表現の同定
            if abs(base - 4.0 / 3.0) < 1e-8:
                ex = "4/3"
            elif abs(base - 4.0 / 3.0 * np.sqrt(2.0 / 3.0)) < 1e-8:
                ex = "(4/3)*sqrt(2/3)"
            elif abs(base - np.sqrt(2.0 / 3.0)) < 1e-8:
                ex = "sqrt(2/3)"
            elif abs(base - 2.0 / 3.0) < 1e-8:
                ex = "2/3"
            elif abs(base - 1.0) < 1e-8:
                ex = "1"
            else:
                ex = f"sqrt({base**2:.6f})"
            log(f"   ({a:>3s}, {b:<3s})     | {np.max(np.abs(G6)):14.8f} | {base:14.8f} | {ex:>20s} | {n1:18.6f}")

    # 2. 内部 54D U* と各粒子・ボソンモードの構築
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
    lam_U_sq = (1.0 / 162.0) ** 2

    def gauge_mode(vec24):
        v = np.zeros(54)
        v[:24] = vec24 / np.linalg.norm(vec24)
        P = (
            np.einsum("i,jk->ijk", v, np.einsum("a,ajk->jk", v, U_star))
            + np.einsum("j,ik->ijk", v, np.einsum("a,iak->ik", v, U_star))
            + np.einsum("k,ij->ijk", v, np.einsum("a,ija->ij", v, U_star))
        )
        return P / np.linalg.norm(P)

    def fermion_mode(idx_5, cp=0):
        o = 24 + 10 * cp
        sub = {o + idx_5, o + 5 + idx_5}
        P = np.zeros((54, 54, 54))
        for i in sub:
            for j in sub:
                P[:24, i, j] = U_star[:24, i, j]
                P[i, j, :24] = U_star[i, j, :24]
                P[i, :24, j] = U_star[i, :24, j]
        return P / np.linalg.norm(P)

    s38, c38 = np.sqrt(3.0 / 8.0), np.sqrt(5.0 / 8.0)
    v_gam = np.zeros(24); v_gam[10] = s38; v_gam[11] = c38
    v_Z = np.zeros(24); v_Z[10] = c38; v_Z[11] = -s38
    v_W = np.zeros(24); v_W[8] = 1.0
    v_glu = np.zeros(24); v_glu[0] = 1.0

    P_gam = gauge_mode(v_gam)
    P_Z = gauge_mode(v_Z)
    P_W = gauge_mode(v_W)
    P_glu = gauge_mode(v_glu)

    P_e1 = fermion_mode(4, cp=0)   # 第 1 世代電子
    P_e2 = fermion_mode(4, cp=1)   # 第 2 世代ミューオン（異世代電子どうし！）
    P_d1 = fermion_mode(0, cp=0)   # 第 1 世代ダウンクォーク

    # [2] 4 つの力すべての結合チャンネルの統一比較表（K = 1, 3, 12, 24）！
    channels = [
        ("EM:     e1(R) x photon(Q)", "R", "Q", P_e1, P_gam, 1.0),
        ("Weak-W: e1(R) x W(Q)     ", "R", "Q", P_e1, P_W,   1.0),
        ("Weak-Z: e1(R) x Z(Q)     ", "R", "Q", P_e1, P_Z,   1.0),
        ("Strong: d1(R) x gluon(Q) ", "R", "Q", P_d1, P_glu, 1.0),
        ("EM(d):  d1(R) x photon(Q)", "R", "Q", P_d1, P_gam, 1.0),
        ("Grav-1: e1(R) x e2(R)    ", "R", "R", P_e1, P_e2,  1.0),
        ("Grav-2: e1(R) x e1(R)/2  ", "R", "R", P_e1, P_e1,  0.5),
        ("Grav-t: e1(R) x e2(t)    ", "R", "t", P_e1, P_e2,  1.0),
        ("Grav-x: e1(R) x e2(xyz)  ", "R", "xyz", P_e1, P_e2, 1.0),
    ]

    log("\n[2] Unified 4-force readout table: g(K) = ||B|| / ||DTri[P_1]|| and alpha(K) = g(K)^2 / (4*pi):")
    log(f"   {'Channel':>25s} | {'base(g)':>10s} | {'K=1 alpha':>12s} | {'K=3 alpha':>12s} | {'K=12 alpha':>13s} | {'K=24 alpha':>13s}")
    log("   " + "-" * 96)
    for label, ea, eb, P1, P2, fac in channels:
        G_int6 = gram(six_pieces_54(U_star, P1, P2), lam_U_sq)
        G_int3 = gram(three_pieces_54(U_star, P1), lam_U_sq)
        G_ext6 = G_ext6_map[(ea, eb)]
        G_ext3 = G_ext3_map[ea]

        def g_of(K):
            n2_sq = float(np.sum((G_ext6 ** K) * G_int6))
            n1_sq = float(np.sum((G_ext3 ** K) * G_int3))
            return fac * np.sqrt(max(0.0, n2_sq) / max(1e-300, n1_sq))

        g1, g3, g12, g24 = g_of(1), g_of(3), g_of(12), g_of(24)
        base_g = g_of(30) / g_of(29) if g_of(29) > 1e-300 else 0.0

        def fmt_a(gv):
            av = (gv ** 2) / (4.0 * np.pi)
            if av == 0.0:
                return "0"
            if av >= 1.0:
                return f"{av:12.4e}"
            return f"1/{1/av:9.2f}"

        log(f"   {label:>25s} | {base_g:10.6f} | {fmt_a(g1):>12s} | {fmt_a(g3):>12s} | {fmt_a(g12):>13s} | {fmt_a(g24):>13s}")

    log(f"\nElapsed: {time.time() - t0:.2f} s")
    with open(OUT, "w", encoding="utf-8") as f:
        f.write("\n".join(_lines) + "\n")
    log(f"Saved to {OUT}")


if __name__ == "__main__":
    main()
