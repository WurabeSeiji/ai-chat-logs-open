#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
G2 の 3 形式 φ（八元数の虚部の積表）の Tri 結晶としての性質（Claude Code 検算、速報 D 用）

(a) φ_abc = O[a+1,b+1,c+1]（a,b,c = 0..6、八元数表の虚部どうしの積の虚部）が
    Tri(φ) = λ φ（λ > 0）の厳密な結晶であることの確認。
(b) 接空間スペクトル：Λ³(R^7)（完全反対称）の中と、テンソル全体 R^{7^3} の中。
    各固有空間が「単位元型の方向」v_a δ_bc（3 通りの脚の置き方、計 3N 次元）にどれだけ入っているか。
(c) κ 結合（規約 A：T' = Norm((1-κ)T + κ Tri(T)/||Tri(T)||)）での線形安定性。
    λ > 0 の固定点では Tri(U)/||Tri(U)|| = +U なので、乗数は μ_κ = 1 - κ + κ μ（符号の反転なし）。
(d) 非線形：8 次元に埋め込んだ φ に、八元数表の実単位 e0 を含む成分（表から φ を除いた残り）を
    ε だけ足し、純粋な Tri（規格化つき）で 400 ステップ反復する。八元数表の周期 2 軌道
    {O, Tri(O)} への距離、φ への距離、e0 を含む成分の割合を記録する。
乱数なし。
"""
import itertools

import numpy as np

from cmp_ops_common_v0 import cd_table, linearize, op_tri, proj_dist


def antisym(T):
    return (T + T.transpose(1, 2, 0) + T.transpose(2, 0, 1)
            - T.transpose(1, 0, 2) - T.transpose(0, 2, 1) - T.transpose(2, 1, 0)) / 6.0


def g2_phi():
    O = cd_table(8)
    phi = np.zeros((7, 7, 7))
    for a, b, c in itertools.permutations(range(7), 3):
        phi[a, b, c] = O[a + 1, b + 1, c + 1]
    return phi


def unit_element_basis(N):
    """v_a δ_bc を 3 通りの脚の位置に置いた 3N 本のベクトルの正規直交基底。"""
    vecs = []
    for pos in range(3):
        for a in range(N):
            T = np.zeros((N, N, N))
            for b in range(N):
                idx = [b, b, b]
                idx[pos] = a
                T[tuple(idx)] += 1.0
            vecs.append(T.ravel())
    Q, s, _ = np.linalg.svd(np.array(vecs).T, full_matrices=False)
    return Q[:, s > 1e-10]


def tangent_matrix(U):
    N = U.shape[0]
    u = U.ravel() / np.linalg.norm(U)
    lam = float(np.sum(op_tri(U) * U) / np.sum(U * U))
    # linearize は DTri_U[δ]（3 項の和）を返す。λ で割って接空間の乗数 M = DTri_U / λ にする。
    M = np.array([linearize(op_tri, U, np.eye(N ** 3)[n].reshape(N, N, N)).ravel()
                  for n in range(N ** 3)]).T / lam
    P = np.eye(N ** 3) - np.outer(u, u)
    return P @ M @ P, lam


def grouped(vals, vecs, Q=None, tol=1e-6):
    order = np.argsort(-vals.real)
    vals, vecs = vals[order], vecs[:, order]
    out, i = [], 0
    while i < len(vals):
        j = i
        while j < len(vals) and abs(vals[j].real - vals[i].real) < tol:
            j += 1
        share = None
        if Q is not None:
            V, _ = np.linalg.qr(np.real(vecs[:, i:j]))
            share = float(np.linalg.norm(Q.T @ V) ** 2 / (j - i))
        out.append((vals[i].real, j - i, share))
        i = j
    return out


def main():
    lines = []

    def log(s=""):
        print(s, flush=True)
        lines.append(s)

    log("=" * 92)
    log("G2 3-form φ as a Tri crystal (Claude Code check for Rapid Report D)")
    log("=" * 92)

    phi = g2_phi()
    N = 7
    asym_err = np.linalg.norm(phi - antisym(phi))
    U = phi / np.linalg.norm(phi)
    TU = op_tri(U)
    lam = float(np.sum(TU * U))
    log(f"(a) ||φ||^2 = {np.sum(phi**2):.0f}, nonzero entries = {np.count_nonzero(phi)}, "
        f"antisymmetry error = {asym_err:.1e}")
    log(f"    Tri(U) = λ U with λ = {lam:+.10f} (1/14 = {1/14:.10f}), residual = {np.linalg.norm(TU - lam*U):.1e}")

    # (b) tangent spectra
    M, lam_ = tangent_matrix(U)
    # Λ³ への制限
    A = np.array([antisym(np.eye(N ** 3)[n].reshape(N, N, N)).ravel() for n in range(N ** 3)]).T
    Ua, sa, _ = np.linalg.svd(A)
    B = Ua[:, sa > 1e-10]  # Λ³ の正規直交基底（35 次元）
    MA = B.T @ M @ B
    va, wa = np.linalg.eig(MA)
    log(f"\n(b) Λ³(R^7) (dim {B.shape[1]}): tangent multipliers μ (max|Im| {np.abs(va.imag).max():.1e})")
    for v, m, _ in grouped(va, wa):
        log(f"    μ = {v:+.6f} ×{m}")
    Q = unit_element_basis(N)
    vf, wf = np.linalg.eig(M)
    log(f"\n    full tensor space R^{{7^3}} (dim {N**3}): (max|Im| {np.abs(vf.imag).max():.1e})")
    for v, m, sh in grouped(vf, wf, Q)[:8]:
        log(f"    μ = {v:+.6f} ×{m:<3d}  share in unit-element span v_a δ_bc: {sh:.3f}")
    vmin = grouped(vf, wf, Q)[-1]
    log(f"    (most negative: μ = {vmin[0]:+.6f} ×{vmin[1]}, unit-element share {vmin[2]:.3f})")
    allv = grouped(vf, wf, Q)
    top_abs = sorted(allv, key=lambda r: -abs(r[0]))[:2]
    log("    largest |μ|: " + ", ".join(f"{r[0]:+.6f} ×{r[1]} (share {r[2]:.3f})" for r in top_abs))

    # (c) κ stability under convention A (λ > 0 → μ_κ = 1 - κ + κ μ)
    log("\n(c) κ coupling, convention A, λ > 0 → μ_κ = 1 - κ + κ μ ; stable iff |μ_κ| < 1")
    for label, mu in [("Λ³ μ = -5/3", -5.0 / 3.0), ("full μ = " + f"{top_abs[0][0]:+.6f}", top_abs[0][0]),
                      ("full μ = " + f"{top_abs[1][0]:+.6f}", top_abs[1][0])]:
        if mu < 1:
            log(f"    {label}: stable for 0 < κ < 2/(1-μ) = {2/(1-mu):.4f}")
        else:
            log(f"    {label}: μ_κ = 1 + κ(μ-1) > 1 for every κ > 0 (never stabilized)")

    # (d) nonlinear: φ8 + ε·(unit part) under pure Tri
    O = cd_table(8)
    phi8 = np.zeros((8, 8, 8))
    phi8[1:, 1:, 1:] = phi
    unit = O - phi8
    share_O = np.sum(unit ** 2) / np.sum(O ** 2)
    TO = op_tri(O)
    log(f"\n(d) nonlinear: T0 = φ8/||φ8|| + ε·unit/||unit||, unit = O - φ8 (e0-containing entries), pure Tri, 400 steps")
    log(f"    reference: e0-share of the octonion table = {share_O:.4f} (= 22/64 = {22/64:.4f}); "
        f"O is period-2: dist(O, Tri^2 O) = {proj_dist(O, op_tri(TO)):.1e}")
    for eps in (1e-3, 1e-1, 0.5):
        T = phi8 / np.linalg.norm(phi8) + eps * unit / np.linalg.norm(unit)
        T = T / np.linalg.norm(T)
        track = []
        for s in range(1, 3201):
            P = op_tri(T)
            T = P / np.linalg.norm(P)
            if s in (5, 10, 20, 50, 100, 200, 400, 800, 1600, 3200):
                track.append(f"{s}:{min(proj_dist(T, O), proj_dist(T, TO)):.2e}")
            if s == 400:
                T400 = T.copy()
        log(f"    ε = {eps:<6g}: dist to octonion orbit by step: " + " ".join(track))
        T = T400
        dO = min(proj_dist(T, O), proj_dist(T, TO))
        dphi = proj_dist(T, phi8)
        e0 = sum(T[i, j, k] ** 2 for i, j, k in itertools.product(range(8), repeat=3) if 0 in (i, j, k))
        log(f"    ε = {eps:<6g}: dist to octonion orbit {{O, Tri(O)}} = {dO:.3e}, dist to φ = {dphi:.3f}, "
            f"e0-share = {e0:.4f}")
    # (e) Part XIII 実験 3 の着地点の同定：Λ³(R^8) で su(3) から規約 A の κ 写像を回した終着点
    from cmp_ops_common_v0 import su3_f
    log("\n(e) identification of the convention-A endpoint in Λ³(R^8) starting near su(3) (800 steps)")
    i, j, k = np.meshgrid(*[np.arange(8)] * 3, indexing="ij")
    d = antisym(np.cos(0.7 * i + 1.3 * j + 2.1 * k + 0.4))
    for kap in (0.25, 0.55, 0.80):
        T = antisym(su3_f() / np.linalg.norm(su3_f()) + 1e-3 * d / np.linalg.norm(d))
        T /= np.linalg.norm(T)
        for _ in range(800):
            P = op_tri(T)
            T = antisym((1 - kap) * T + kap * P / np.linalg.norm(P))
            T /= np.linalg.norm(T)
        lamT = float(np.sum(op_tri(T) * T))
        G = np.einsum("acd,bcd->ab", T, T)
        ev = np.sort(np.linalg.eigvalsh(G))[::-1]
        log(f"    κ = {kap:.2f}: λ = {lamT:+.6f}, Gram matrix Σ T_acd T_bcd eigenvalues / max = "
            + " ".join(f"{x:.4f}" for x in ev / ev[0]))
    log("    (G2 3-form φ: λ = +1/14, Gram rank 7 and flat; su(2): λ = -1/6, Gram rank 3 and flat)")
    open("results/cmp_ops_g2_phi_spectrum_v0.txt", "w").write("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
