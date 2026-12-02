#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
検証 A：1 層真空 H = O_8 上の 2 粒子サンドイッチ結合頂点 B_H(P_1, P_2) の厳密構造。

生の多項式展開（新しい割り算・規格化なし、乱数なし）：
  Tri(H + P1 + P2)_j = Tri(H)_j
                     + DTri_H[P1]_j + DTri_H[P2]_j
                     + B_H(P1, P2)_j + (1/2)B_H(P1, P1)_j + (1/2)B_H(P2, P2)_j
                     + Tri(P1 + P2)_j
ここで
  B_H(P1, P2)_j = Σ_p ( H_p P1_j P2_p + H_p P2_j P1_p
                      + P1_p H_j P2_p + P2_p H_j P1_p
                      + P1_p P2_j H_p + P2_p P1_j H_p ).

調べる内容：
1. H = O_8 の (1+3)+(1+3) スライス分解（t={0}, xyz={1,2,3}, R={4}, Q={5,6,7}）における
   DTri_H（1 粒子項）と B_H(P_α, P_β)（2 粒子結合頂点）の厳密整数係数と閉包性。
2. 3 脚すべてを H_quat={0,1,2,3} と H_ell={4,5,6,7} に分けた 2 ブロック（H^3 と H·(Hℓ)^2）
   での厳密整数展開。
3. 512 次元空間における D(Tri^2) 固有空間（不安定 28, 中立 210, 安定 273, 動径 1）の間の
   基底不変な 2 体結合強度 W(μ1, μ2 -> μ3) = Σ_{a,b} ||Π_{E3} B_H(e_a, e_b)||_F^2。
"""
import itertools
from fractions import Fraction

import numpy as np

from bm_product_algebra_tables_v0 import make_mult_table

OUT = "results/tri_loop_2body_vertex_o8_v0.txt"
_lines = []


def log(s=""):
    print(s, flush=True)
    _lines.append(str(s))


def get_o8_int():
    t = make_mult_table(8)
    H = np.zeros((8, 8, 8), dtype=np.int64)
    for i, j, k in itertools.product(range(8), repeat=3):
        v = int(round(float(t[i][j][k])))
        assert v in (-1, 0, 1)
        H[i, j, k] = v
    return H


def tri_int(T):
    # M_j = T[:, j, :], Tri(T)_j = Σ_p M_p M_j M_p
    out = np.zeros_like(T)
    for j in range(8):
        Mj = T[:, j, :]
        acc = np.zeros((8, 8), dtype=T.dtype)
        for p in range(8):
            Mp = T[:, p, :]
            acc += Mp @ Mj @ Mp
        out[:, j, :] = acc
    return out


def dtri_int(H, P):
    """1 次項 DTri_H[P]_j = Σ_p (H_p H_j P_p + H_p P_j H_p + P_p H_j H_p)"""
    out = np.zeros_like(H)
    for j in range(8):
        Hj, Pj = H[:, j, :], P[:, j, :]
        acc = np.zeros((8, 8), dtype=H.dtype)
        for p in range(8):
            Hp, Pp = H[:, p, :], P[:, p, :]
            acc += Hp @ Hj @ Pp + Hp @ Pj @ Hp + Pp @ Hj @ Hp
        out[:, j, :] = acc
    return out


def vertex_B_int(H, P1, P2):
    """2 次交差項 B_H(P1, P2)_j（対称双線形、自己反作用は (1/2) B_H(P, P)）"""
    out = np.zeros_like(H)
    for j in range(8):
        Hj, P1j, P2j = H[:, j, :], P1[:, j, :], P2[:, j, :]
        acc = np.zeros((8, 8), dtype=H.dtype)
        for p in range(8):
            Hp, P1p, P2p = H[:, p, :], P1[:, p, :], P2[:, p, :]
            acc += (
                Hp @ P1j @ P2p + Hp @ P2j @ P1p
                + P1p @ Hj @ P2p + P2p @ Hj @ P1p
                + P1p @ P2j @ Hp + P2p @ P1j @ Hp
            )
        out[:, j, :] = acc
    return out


def decompose_on_basis_exact(T, basis_dict):
    """直交整数基底 {name: B_a} 上に厳密有理数で射影し、残差が 0 か返す。"""
    coeffs = {}
    recon = np.zeros(T.shape, dtype=np.float64)
    for nm, B in basis_dict.items():
        num = int(np.sum(T * B))
        den = int(np.sum(B * B))
        fr = Fraction(num, den)
        coeffs[nm] = fr
        recon += float(fr) * B
    resid = float(np.max(np.abs(T - recon)))
    return coeffs, resid


def main():
    H = get_o8_int()

    # まず多項式展開の恒等式を厳密整数で確認（決定論的整数テンソル P1, P2）
    P1_test = np.zeros((8, 8, 8), dtype=np.int64)
    P2_test = np.zeros((8, 8, 8), dtype=np.int64)
    P1_test[1, 2, 3] = 1
    P1_test[0, 4, 4] = -1
    P2_test[4, 5, 1] = 1
    P2_test[2, 0, 2] = 1
    lhs = tri_int(H + P1_test + P2_test)
    rhs = (
        tri_int(H)
        + dtri_int(H, P1_test) + dtri_int(H, P2_test)
        + vertex_B_int(H, P1_test, P2_test)
        + vertex_B_int(H, P1_test, P1_test) // 2
        + vertex_B_int(H, P2_test, P2_test) // 2
        + tri_int(P1_test + P2_test)
    )
    assert np.array_equal(lhs, rhs), "Exact polynomial identity failed!"
    log("=" * 96)
    log("0. Exact integer verification of Tri(H + P1 + P2) 4-layer decomposition: EXACT (0 error)")
    log("=" * 96)

    # ------------------------------------------------------------------
    # 1. (1+3)+(1+3) スライス分解: t={0}, xyz={1,2,3}, R={4}, Q={5,6,7}
    # ------------------------------------------------------------------
    sectors = {
        "t": [0],
        "xyz": [1, 2, 3],
        "R": [4],
        "Q": [5, 6, 7],
    }
    P_sec = {}
    for nm, idxs in sectors.items():
        arr = np.zeros((8, 8, 8), dtype=np.int64)
        for j in idxs:
            arr[:, j, :] = H[:, j, :]
        P_sec[nm] = arr
    assert np.array_equal(sum(P_sec.values()), H)

    # 検算: {0,1,2,3} が四元数部分代数になっているか（閉包チェック）
    sub_leak = 0
    for i in range(4):
        for j in range(4):
            for k in range(4, 8):
                if H[i, j, k] != 0:
                    sub_leak += 1
    log("\n" + "=" * 96)
    log("1. (1+3)+(1+3) slice decomposition of H = O_8: t={0}, xyz={1,2,3}, R={4}, Q={5,6,7}")
    log(f"   Quaternion subalgebra closure check on {{0,1,2,3}}: nonzero leaks = {sub_leak}")
    log("=" * 96)
    log("   Norms^2: " + ", ".join(f"||P_{nm}||^2={int(np.sum(P_sec[nm]**2))}" for nm in ("t", "xyz", "R", "Q")))

    log("\n   [1a] 1-body operator DTri_H[P_alpha] expanded on {P_t, P_xyz, P_R, P_Q}:")
    names = ["t", "xyz", "R", "Q"]
    for a in names:
        D = dtri_int(H, P_sec[a])
        co, res = decompose_on_basis_exact(D, P_sec)
        cstr = ", ".join(f"{k}:{str(co[k]):>4s}" for k in names)
        log(f"     DTri_H[P_{a:3s}] = ({cstr})   [max_resid={res:.1e}]")

    log("\n   [1b] 2-body vertex B_H(P_alpha, P_beta) expanded on {P_t, P_xyz, P_R, P_Q}:")
    log("        (Note: self-backreaction is (1/2) B_H(P_a, P_a); 2-body cross term is B_H(P_a, P_b) for a!=b)")
    for i, a in enumerate(names):
        for b in names[i:]:
            B = vertex_B_int(H, P_sec[a], P_sec[b])
            co, res = decompose_on_basis_exact(B, P_sec)
            cstr = ", ".join(f"{k}:{str(co[k]):>4s}" for k in names)
            kind = "SELF (x2)" if a == b else "CROSS    "
            log(f"     B_H(P_{a:3s}, P_{b:3s}) [{kind}] = ({cstr})   [max_resid={res:.1e}]")

    log("\n   [1c] 3-body pure self-interaction Tri(P_alpha):")
    for a in names:
        T3 = tri_int(P_sec[a])
        co, res = decompose_on_basis_exact(T3, P_sec)
        cstr = ", ".join(f"{k}:{str(co[k]):>4s}" for k in names)
        log(f"     Tri(P_{a:3s}) = ({cstr})   [max_resid={res:.1e}]")

    # ------------------------------------------------------------------
    # 2. 3 脚すべてを H_quat={0,1,2,3} と H_ell={4,5,6,7} に分けた 2 ブロック分解
    #    H = H_HH + H_LL_mix（H^3 ブロック + H·(Hℓ)^2 ブロック）
    # ------------------------------------------------------------------
    H_quat = np.zeros((8, 8, 8), dtype=np.int64)
    H_mix = np.zeros((8, 8, 8), dtype=np.int64)
    for i, j, k in itertools.product(range(8), repeat=3):
        if H[i, j, k] == 0:
            continue
        cnt_ell = (i >= 4) + (j >= 4) + (k >= 4)
        assert cnt_ell in (0, 2), f"Unexpected odd ell count at {(i,j,k)}"
        if cnt_ell == 0:
            H_quat[i, j, k] = H[i, j, k]
        else:
            H_mix[i, j, k] = H[i, j, k]
    assert np.array_equal(H_quat + H_mix, H)

    # さらに H_quat と H_mix をそれぞれ t/xyz と R/Q のスライスで細分（合計 6 ブロック？いや、
    # cnt_ell=0 は j in {0,1,2,3} のみ -> H_quat_t, H_quat_xyz;
    # cnt_ell=2 は j in {0,1,2,3} (i,k in Hℓ) -> H_mix_t, H_mix_xyz,
    # および j in {4,5,6,7} (i,k の一方が H, 他方が Hℓ) -> H_mix_R, H_mix_Q の 6 ブロック！）
    B6 = {}
    for nm in ("qt", "qxyz", "mt", "mxyz", "mR", "mQ"):
        B6[nm] = np.zeros((8, 8, 8), dtype=np.int64)
    for i, j, k in itertools.product(range(8), repeat=3):
        v = H[i, j, k]
        if v == 0:
            continue
        cnt_ell = (i >= 4) + (j >= 4) + (k >= 4)
        if cnt_ell == 0:
            key = "qt" if j == 0 else "qxyz"
        else:
            if j == 0:
                key = "mt"
            elif j in (1, 2, 3):
                key = "mxyz"
            elif j == 4:
                key = "mR"
            else:
                key = "mQ"
        B6[key][i, j, k] = v
    assert np.array_equal(sum(B6.values()), H)

    log("\n" + "=" * 96)
    log("2. 6-block full-leg (H_quat + H_ell) x (t, xyz, R, Q) decomposition of H = O_8")
    log("   Blocks: qt (H^3, j=0), qxyz (H^3, j=1..3), mt (H_ell^2, j=0), mxyz (H_ell^2, j=1..3), mR (j=4), mQ (j=5..7)")
    log("   Norms^2: " + ", ".join(f"{k}:{int(np.sum(B6[k]**2))}" for k in B6))
    log("=" * 96)
    b6_names = ["qt", "qxyz", "mt", "mxyz", "mR", "mQ"]
    log("   [2a] 1-body DTri_H[B_alpha]:")
    for a in b6_names:
        D = dtri_int(H, B6[a])
        co, res = decompose_on_basis_exact(D, B6)
        cstr = ", ".join(f"{k}:{str(co[k]):>4s}" for k in b6_names)
        log(f"     DTri_H[{a:4s}] = ({cstr})   [resid={res:.1e}]")

    log("\n   [2b] 2-body vertex B_H(B_alpha, B_beta) (showing closure residual & coefficients):")
    for i, a in enumerate(b6_names):
        for b in b6_names[i:]:
            B = vertex_B_int(H, B6[a], B6[b])
            co, res = decompose_on_basis_exact(B, B6)
            nz_str = ", ".join(f"{k}:{co[k]}" for k in b6_names if co[k] != 0)
            if not nz_str:
                nz_str = "0"
            log(f"     B_H({a:4s}, {b:4s}) = {nz_str:44s} [resid={res:.1e}]")

    # ------------------------------------------------------------------
    # 3. 512 次元空間での D(F^2) 固有空間（25/9: 28, 1: 210, 1/9: 273, 0: 1）間の
    #    基底不変 2 体結合テンソル強度 W(μ1, μ2 -> μ3)
    # ------------------------------------------------------------------
    log("\n" + "=" * 96)
    log("3. Basis-invariant 2-body coupling selection rules among the 512D eigenspaces of D(F^2)")
    log("   Eigenspaces at H = O_8 (normalized): U(25/9, dim=28), N(1, dim=210), S(1/9, dim=273), R(0, dim=1)")
    log("=" * 96)
    Hf = H.astype(np.float64)
    # 厳密方向微分で DTri_H と DTri_{H1} を組む（H1 = Tri(H)/6）
    H1 = tri_int(H) // 6  # exact integer (M_0 flipped)
    H1f = H1.astype(np.float64)

    def dtri_mat(H_arr):
        M = np.zeros((512, 512), dtype=np.float64)
        for idx in range(512):
            E = np.zeros(512, dtype=np.float64)
            E[idx] = 1.0
            P = E.reshape(8, 8, 8)
            M[:, idx] = np.einsum("ipq,qjr,rpk->ijk", H_arr, H_arr, P, optimize=True).ravel()
            M[:, idx] += np.einsum("ipq,qjr,rpk->ijk", H_arr, P, H_arr, optimize=True).ravel()
            M[:, idx] += np.einsum("ipq,qjr,rpk->ijk", P, H_arr, H_arr, optimize=True).ravel()
        return M

    # 単位球面規格化 F(U) = Tri(U)/||Tri(U)|| の接射影つき 2 ステップ微分 DF^2
    # H のノルムは 8 (||H||^2 = 64)、||Tri(H)|| = 6 * 8 = 48
    u0 = Hf.ravel() / 8.0
    u1 = H1f.ravel() / 8.0
    P_tan0 = np.eye(512) - np.outer(u0, u0)
    P_tan1 = np.eye(512) - np.outer(u1, u1)
    J1 = P_tan1 @ (dtri_mat(Hf) / 6.0) @ P_tan0
    J2 = P_tan0 @ (dtri_mat(H1f) / 6.0) @ P_tan1
    J_F2 = J2 @ J1
    # J_F2 が対称か確認
    asym = float(np.max(np.abs(J_F2 - J_F2.T)))
    log(f"   Symmetry check ||J_F2 - J_F2^T||_max = {asym:.2e}")
    # 対称化せず一般固有値分解でもよいが、対称なら eigh で厳密直交基底が得られる
    if asym < 1e-12:
        evals, evecs = np.linalg.eigh(0.5 * (J_F2 + J_F2.T))
    else:
        evals, evecs = np.linalg.eig(J_F2)
        evals = evals.real
        evecs = evecs.real

    groups = {
        "U(25/9)": np.where(np.abs(evals - 25.0 / 9.0) < 1e-6)[0],
        "N(1)   ": np.where(np.abs(evals - 1.0) < 1e-6)[0],
        "S(1/9) ": np.where(np.abs(evals - 1.0 / 9.0) < 1e-6)[0],
        "Rad(0) ": np.where(np.abs(evals) < 1e-6)[0],
    }
    log("   Eigenspace dims: " + ", ".join(f"{k.strip()}={len(v)}" for k, v in groups.items()))
    assert sum(len(v) for v in groups.values()) == 512

    # 各固有空間の直交基底（512 x d_g）と射影行列 Q_g^T (d_g x 512)
    Q = {k: evecs[:, idxs] for k, idxs in groups.items()}
    # 計算高速化のため、生の B_H(P1, P2) を 2 体テンソルとして使う
    # 全 512x512 ペアは 26万回なので、U(28), Rad(1) と、N(210), S(273) は
    # バッチ einsum（1 回に全 512 基底と掛け算）で 2 秒以内に厳密全数計算できる！
    # B_H(P1, P2)_ijk = Σ_p ( H_{ipq} P1_{qjr} P2_{rpk} + ... )
    # P1 を固定して線形作用素 L(P1): P2 -> B_H(P1, P2) を組むと、
    # 各グループ g1 の基底 e_a (a=1..d1) に対して L(e_a) @ Q[g2] を計算すれば全ペアが一発で出る！
    g_names = ["U(25/9)", "N(1)   ", "S(1/9) ", "Rad(0) "]
    W = {(g1, g2, g3): 0.0 for g1 in g_names for g2 in g_names for g3 in g_names}

    # バッチ計算：Q_all は (512, 512) を (8, 8, 8, 512) に整形
    # ある P1 (8,8,8) に対して、P2 の全 512 基底への作用 B_H(P1, Q_all) を一発で einsum
    # まず P1 を回す：512 回 × 6 項の (8,8,8,512) 積は超高速（~1 秒）
    Q_mat = np.hstack([Q[g] for g in g_names])  # (512, 512) orthogonal
    Q_tens = Q_mat.reshape(8, 8, 8, 512)
    # グループごとのスライス範囲
    sl = {}
    off = 0
    for g in g_names:
        d = Q[g].shape[1]
        sl[g] = slice(off, off + d)
        off += d

    for g1 in g_names:
        B1 = Q[g1]
        for a in range(B1.shape[1]):
            P1 = B1[:, a].reshape(8, 8, 8)
            # 6 terms of B_H(P1, P2)_{ijk, m} for m=0..511
            # Term 1: H_p P1_j P2_p -> H_{ipq} P1_{qjr} Q_{rpkm}
            # Let's use explicit index contraction on (i,j,k,m):
            # M_p = T[:, p, :] => (M_p)_{ab} = T_{apb}
            # (H_p P1_j P2_p)_{ik} = Σ_{p,q,r} H_{ipq} P1_{qjr} P2_{rpk}
            HP1 = np.einsum("ipq,qjr->ipjr", Hf, P1)          # (8,8,8,8)
            t1 = np.einsum("ipjr,rpkm->ijkm", HP1, Q_tens)
            # Term 2: H_p P2_j P1_p -> Σ_{p,q,r} H_{ipq} P2_{qjr} P1_{rpk}
            HP1_2 = np.einsum("ipq,rpk->iqrk", Hf, P1)        # (8,8,8,8)
            t2 = np.einsum("iqrk,qjrm->ijkm", HP1_2, Q_tens)
            # Term 3: P1_p H_j P2_p -> Σ_{p,q,r} P1_{ipq} H_{qjr} P2_{rpk}
            P1H = np.einsum("ipq,qjr->ipjr", P1, Hf)
            t3 = np.einsum("ipjr,rpkm->ijkm", P1H, Q_tens)
            # Term 4: P2_p H_j P1_p -> Σ_{p,q,r} P2_{ipq} H_{qjr} P1_{rpk}
            HP1_4 = np.einsum("qjr,rpk->qjkp", Hf, P1)
            t4 = np.einsum("ipqm,qjkp->ijkm", Q_tens, HP1_4)
            # Term 5: P1_p P2_j H_p -> Σ_{p,q,r} P1_{ipq} P2_{qjr} H_{rpk}
            P1H_5 = np.einsum("ipq,rpk->iqrk", P1, Hf)
            t5 = np.einsum("iqrk,qjrm->ijkm", P1H_5, Q_tens)
            # Term 6: P2_p P1_j H_p -> Σ_{p,q,r} P2_{ipq} P1_{qjr} H_{rpk}
            P1H_6 = np.einsum("qjr,rpk->qjkp", P1, Hf)
            t6 = np.einsum("ipqm,qjkp->ijkm", Q_tens, P1H_6)

            Bout = (t1 + t2 + t3 + t4 + t5 + t6).reshape(512, 512)
            # Q_mat^T @ Bout gives (out_basis_index, in_basis_index)
            C = Q_mat.T @ Bout
            C2 = C * C
            for g2 in g_names:
                for g3 in g_names:
                    W[(g1, g2, g3)] += float(np.sum(C2[sl[g3], sl[g2]]))

    log("\n   Total squared vertex strength W(g1, g2 -> g3) = Σ ||Π_{g3} B_H(e_a, e_b)||_F^2 (and per-pair avg):")
    for i, g1 in enumerate(g_names):
        for g2 in g_names[i:]:
            d1, d2 = Q[g1].shape[1], Q[g2].shape[1]
            parts = []
            for g3 in g_names:
                val = W[(g1, g2, g3)]
                avg = val / (d1 * d2)
                if val > 1e-8:
                    parts.append(f"->{g3.strip()}:{val:10.2f} (avg={avg:.4f})")
                else:
                    parts.append(f"->{g3.strip()}:     0")
            log(f"     ({g1.strip():7s}, {g2.strip():7s}) | " + " | ".join(parts))

    with open(OUT, "w", encoding="utf-8") as f:
        f.write("\n".join(_lines) + "\n")
    log(f"\nSaved to {OUT}")


if __name__ == "__main__":
    main()
