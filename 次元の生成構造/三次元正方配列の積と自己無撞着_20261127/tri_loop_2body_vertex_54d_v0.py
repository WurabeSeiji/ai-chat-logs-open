#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
検証 C：54 次元結晶 U* = su(5) ⊕ 3(5 ⊕ 5bar) の su(5) 不変 10 次元空間における
2 粒子結合頂点 B_{U*}(P_1, P_2) の厳密構造（乱数なし）。

既存の hexagon_exp6_54d_kappa_v0 と hexagon_exp10_54d_symmetry_restricted_v0 をそのまま import し、
10 次元不変空間 = span{u0 (=U*), v_p (平面内 -21/8), E_8 (3複製 su(3)随伴 33/16)} 上で、
生の多項式展開
  Tri(U* + P1 + P2) = Tri(U*) + DTri[P1] + DTri[P2]
                    + B_{U*}(P1, P2) + (1/2)B_{U*}(P1, P1) + (1/2)B_{U*}(P2, P2)
                    + Tri(P1 + P2)
の 2 次結合頂点 B_{U*}(P1, P2) を全ペアについて計算し、
1. 10 次元空間への閉包残差（漏れゼロ確認）
2. 3 セクター {u0, v_p, E_8} 間の厳密結合係数（および有理数同定）
3. E_8 x E_8 -> E_8 が su(3) の完全対称 d-記号 {X, Y}_0 に比例するかの検証
4. 対称群（S_3, A_4, U(3)）ごとの 2 次結合の残存構造
を報告する。
"""
import time
from fractions import Fraction

import numpy as np

import hexagon_exp6_54d_kappa_v0 as m
import hexagon_exp10_54d_symmetry_restricted_v0 as e10

OUT = "results/tri_loop_2body_vertex_54d_v0.txt"
_lines = []


def log(s=""):
    print(s, flush=True)
    _lines.append(str(s))


def vertex_B(H, P1, P2):
    """
    3 次斉次 Tri の厳密な 2 次交差項 B_H(P1, P2) を多項式分極で抽出（誤差 1e-16）：
      Tri(H + P1 + P2) - Tri(H + P1) - Tri(H + P2) + Tri(H)
      - Tri(P1 + P2) + Tri(P1) + Tri(P2) = B_H(P1, P2)
    （検算として (H + t P1 + s P2) の t*s 係数と厳密に一致）
    """
    return (
        m.tri(H + P1 + P2)
        - m.tri(H + P1) - m.tri(H + P2) + m.tri(H)
        - m.tri(P1 + P2) + m.tri(P1) + m.tri(P2)
    )


def approx_frac(x, max_den=10000):
    if abs(x) < 1e-12:
        return "0"
    fr = Fraction(x).limit_denominator(max_den)
    if abs(float(fr) - x) < 1e-9 * max(1.0, abs(x)):
        return f"{fr} ({x:.10f})"
    return f"{x:.10f}"


def main():
    t0 = time.time()
    U = m.build_54()
    tU = m.tri(U)
    lam = float(np.vdot(tU, U))
    res_U = float(np.linalg.norm(tU - lam * U) / np.linalg.norm(tU))

    log("=" * 96)
    log("Verification C: 2-body sandwich vertex B_{U*}(P1, P2) on the 10D su(5)-invariant space of 54D U*")
    log("=" * 96)
    log(f"   U* crystal check: lam = {lam:.15f} (exact 1/162 = {1/162:.15f}), resid = {res_U:.2e}")

    # 10 次元基底（hexagon_exp10b と同一）
    Bf = e10.base_f()
    Bcc = [e10.base_cd(c, c, False) for c in range(3)]
    pairs = [(0, 1), (0, 2), (1, 2)]
    B0 = [e10.base_cd(c, d, False) for c, d in pairs]
    B1 = [e10.base_cd(c, d, True) for c, d in pairs]

    # 正規直交基底を 3 セクターに分けて構成：
    #   u0 = U* (dim 1)
    #   vp = 平面内の U* に直交する単位ベクトル (dim 1, Bf の係数が正になる向きに固定)
    #   E_8 = 8 本のゲルマン行列対応の正規直交基底 (dim 8)
    #     λ1..λ8 の 3x3 トレースレスエルミート行列 H_a (Tr(H_a H_b) = 2 δ_ab) をそのままテンソルへ写す！
    #     これにより、E_8 の基底が厳密に標準 su(3) ゲルマン基底と 1 対 1 対応する！
    u0 = U.copy()
    sumBcc = sum(Bcc)
    vp = Bf / np.linalg.norm(Bf)
    vp = vp - np.vdot(vp, u0) * u0
    vp = vp / np.linalg.norm(vp)
    # 確認：Bf 成分の符号が正
    assert np.vdot(vp, Bf) > 0

    # ゲルマン行列 λ_1 .. λ_8 (実対称 S + i 実反対称 A)
    # Bcc[c] のノルムと B0[c,d], B1[c,d] のノルムを確認して厳密に揃える
    n_cc = float(np.linalg.norm(Bcc[0]))
    n_0 = float(np.linalg.norm(B0[0]))
    n_1 = float(np.linalg.norm(B1[0]))
    log(f"   Raw basis norms: ||Bf||={np.linalg.norm(Bf):.6f}, ||Bcc||={n_cc:.6f}, ||B0||={n_0:.6f}, ||B1||={n_1:.6f}")

    # 3x3 エルミート行列 M = S + i A に対するテンソルマップ T(M):
    #   対角 c=0,1,2 -> S_cc * Bcc[c] / n_cc
    #   非対角 c<d  -> (S_cd * B0[c,d] / n_0 + A_cd * B1[c,d] / n_1) * sqrt(2)
    # これで ||T(M)||_F^2 = Tr(M^2) となるか確認！
    # （S_cc^2 + 2 S_cd^2 + 2 A_cd^2 = Tr(M^2) なので、||T(M)||^2 = Σ S_cc^2 + 2 Σ_{c<d} (S_cd^2 + A_cd^2) = Tr(M^2)！）
    gell_mann = [
        np.array([[0, 1, 0], [1, 0, 0], [0, 0, 0]], dtype=complex),                     # λ1
        np.array([[0, -1j, 0], [1j, 0, 0], [0, 0, 0]], dtype=complex),                  # λ2
        np.array([[1, 0, 0], [0, -1, 0], [0, 0, 0]], dtype=complex),                    # λ3
        np.array([[0, 0, 1], [0, 0, 0], [1, 0, 0]], dtype=complex),                     # λ4
        np.array([[0, 0, -1j], [0, 0, 0], [1j, 0, 0]], dtype=complex),                  # λ5
        np.array([[0, 0, 0], [0, 0, 1], [0, 1, 0]], dtype=complex),                     # λ6
        np.array([[0, 0, 0], [0, 0, -1j], [0, 1j, 0]], dtype=complex),                  # λ7
        np.array([[1, 0, 0], [0, 1, 0], [0, 0, -2]], dtype=complex) / np.sqrt(3.0),     # λ8
    ]
    pair_idx = {(0, 1): 0, (0, 2): 1, (1, 2): 2}

    def mat_to_tens(M):
        T = np.zeros((54, 54, 54), dtype=np.float64)
        for c in range(3):
            T += float(M[c, c].real) * (Bcc[c] / n_cc)
        for (c, d), k in pair_idx.items():
            s_cd = float(M[c, d].real)
            a_cd = float(M[c, d].imag)
            if abs(s_cd) > 0:
                T += (np.sqrt(2.0) * s_cd) * (B0[k] / n_0)
            if abs(a_cd) > 0:
                T += (np.sqrt(2.0) * a_cd) * (B1[k] / n_1)
        return T / np.sqrt(2.0)  # Tr(λ_a^2) = 2 なので 1/√2 で単位ノルム ||T(λ_a)|| = 1

    E8 = [mat_to_tens(L) for L in gell_mann]
    basis10 = [u0, vp] + E8
    names10 = ["u0", "vp"] + [f"L{a+1}" for a in range(8)]
    Q10 = np.column_stack([T.ravel() for T in basis10])
    orth_err = float(np.max(np.abs(Q10.T @ Q10 - np.eye(10))))
    log(f"   Orthonormality of 10D basis {{u0, vp, L1..L8}}: max |Q^T Q - I| = {orth_err:.2e}")

    # 1 粒子線形化 DTri_{U*}[T] / lam の検算
    log("\n   [1] 1-body operator DTri_{U*}[e_a] / lam on 10D basis:")
    L10 = np.zeros((10, 10))
    leak1 = 0.0
    for a in range(10):
        W = m.dtri(U, basis10[a]) / lam
        c = Q10.T @ W.ravel()
        L10[:, a] = c
        leak1 = max(leak1, float(np.linalg.norm(W.ravel() - Q10 @ c) / max(1e-15, np.linalg.norm(W))))
    log(f"   1-body closure leak outside 10D: {leak1:.2e}")
    log(f"   Diagonal entries DTri/lam: " + ", ".join(f"{names10[a]}:{L10[a,a]:.6f}" for a in range(10)))
    off_diag1 = float(np.max(np.abs(L10 - np.diag(np.diag(L10)))))
    log(f"   Max off-diagonal in 1-body DTri/lam: {off_diag1:.2e}")

    # 2 粒子結合頂点 B_{U*}(e_a, e_b) / lam を全 55 ペアについて計算！
    log("\n   [2] 2-body vertex B_{U*}(e_a, e_b) / lam across all 55 pairs in 10D:")
    C = np.zeros((10, 10, 10))  # C[a, b, c] = <e_c, B_{U*}(e_a, e_b)> / lam
    leak2 = 0.0
    for a in range(10):
        for b in range(a, 10):
            W = vertex_B(U, basis10[a], basis10[b]) / lam
            co = Q10.T @ W.ravel()
            C[a, b, :] = co
            C[b, a, :] = co
            nW = float(np.linalg.norm(W))
            if nW > 1e-14:
                leak2 = max(leak2, float(np.linalg.norm(W.ravel() - Q10 @ co) / nW))
    log(f"   2-body closure leak outside 10D (all 55 pairs): {leak2:.2e}")

    # セクターごとの構造を表示
    log("\n   [2a] Plane sector {u0, vp} x {u0, vp} -> {u0, vp, E8}:")
    for a, b in [(0, 0), (0, 1), (1, 1)]:
        nz = ", ".join(f"{names10[k]}:{approx_frac(C[a,b,k])}" for k in range(10) if abs(C[a, b, k]) > 1e-10)
        log(f"     B({names10[a]}, {names10[b]}) / lam = {nz}")

    log("\n   [2b] Mixed sector {u0, vp} x E8 -> {u0, vp, E8}:")
    for a in (0, 1):
        # C[a, 2:, 2:] がスカラー行列になっているか確認
        sub = C[a, 2:, 2:]
        diag_vals = np.diag(sub)
        off_max = float(np.max(np.abs(sub - np.diag(diag_vals))))
        leak_plane = float(np.max(np.abs(C[a, 2:, :2])))
        log(f"     B({names10[a]}, L_b) / lam: scalar={approx_frac(float(np.mean(diag_vals)))}, "
            f"diag_spread={np.ptp(diag_vals):.2e}, off_diag={off_max:.2e}, leak_to_plane={leak_plane:.2e}")

    log("\n   [2c] Generation-adjoint sector E8 x E8 -> {u0, vp, E8}:")
    # u0 成分、vp 成分が δ_{ab} に比例するか確認
    M_u0 = C[2:, 2:, 0]
    M_vp = C[2:, 2:, 1]
    c_u0 = float(np.mean(np.diag(M_u0)))
    c_vp = float(np.mean(np.diag(M_vp)))
    err_u0 = float(np.max(np.abs(M_u0 - c_u0 * np.eye(8))))
    err_vp = float(np.max(np.abs(M_vp - c_vp * np.eye(8))))
    log(f"     E8 x E8 -> u0: coeff = {approx_frac(c_u0)} * delta_ab  (max_dev={err_u0:.2e})")
    log(f"     E8 x E8 -> vp: coeff = {approx_frac(c_vp)} * delta_ab  (max_dev={err_vp:.2e})")

    # E8 x E8 -> E8 が su(3) の完全対称 d-記号 d_{abc} = (1/4) Tr({λ_a, λ_b} λ_c) に比例するか検証！
    D_sym = np.zeros((8, 8, 8))
    for a in range(8):
        for b in range(8):
            anti = gell_mann[a] @ gell_mann[b] + gell_mann[b] @ gell_mann[a]
            for c in range(8):
                D_sym[a, b, c] = float((0.25 * np.trace(anti @ gell_mann[c])).real)
    C_888 = C[2:, 2:, 2:]
    # 比例定数 alpha_d = <C_888, D_sym> / <D_sym, D_sym>
    alpha_d = float(np.sum(C_888 * D_sym) / np.sum(D_sym * D_sym))
    err_d = float(np.linalg.norm(C_888 - alpha_d * D_sym) / max(1e-15, np.linalg.norm(C_888)))
    log(f"     E8 x E8 -> E8: coeff = {approx_frac(alpha_d)} * d_abc     (rel_err={err_d:.2e})")

    # 検算：具体的な対角・非対角値と 2乗比（有理数確認）
    log(f"\n   [3] Exact square-ratio checks (to identify algebraic factors like sqrt(5), sqrt(3), etc.):")
    for label, val in [
        ("B(vp, vp)->u0", C[1, 1, 0]),
        ("B(vp, vp)->vp", C[1, 1, 1]),
        ("B(vp, L)->L  ", float(np.mean(np.diag(C[1, 2:, 2:])))),
        ("B(L, L)->u0  ", c_u0),
        ("B(L, L)->vp  ", c_vp),
        ("B(L, L)->d_abc", alpha_d),
    ]:
        log(f"     {label:16s}: val = {val:+.12f},  val^2 = {approx_frac(val*val, 100000)}")

    # 3 複製の一様混合方向 v_mix = (L1 + L4 + L6) / sqrt(3)（S_3 不変方向）の自己反作用
    log("\n   [4] S_3-invariant uniform mixing mode v_mix = (L1 + L4 + L6)/sqrt(3):")
    vmix = (E8[0] + E8[3] + E8[5]) / np.sqrt(3.0)
    B_mix = vertex_B(U, vmix, vmix) / lam
    co_mix = Q10.T @ B_mix.ravel()
    # vmix 自身の成分
    vmix_q = Q10.T @ vmix.ravel()
    proj_self = float(np.vdot(co_mix, vmix_q))
    log(f"     (1/2) B(v_mix, v_mix) / lam -> u0: {co_mix[0]/2:+.10f}, vp: {co_mix[1]/2:+.10f}, v_mix: {proj_self/2:+.10f}")
    log(f"     (Note: vp > 0 is toward Bf (su(5)^3 gauge), vp < 0 is toward sum B_cc (matter copies))")

    log(f"\nElapsed: {time.time() - t0:.2f} s")
    with open(OUT, "w", encoding="utf-8") as f:
        f.write("\n".join(_lines) + "\n")
    log(f"Saved to {OUT}")


if __name__ == "__main__":
    main()
