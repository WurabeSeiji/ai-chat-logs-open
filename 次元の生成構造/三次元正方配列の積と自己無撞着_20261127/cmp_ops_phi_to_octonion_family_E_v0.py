#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
速報 E 用（続き）：八元数の周期 2 軌道の中立方向の正体。

(a) Tri の対称性は GL(N)×O(N)：T → (X ⊗ Y ⊗ X^{-T}) T （X ∈ GL(N), Y ∈ O(N)）で
    Tri(gT) = g Tri(T)。縮約の相手が「第 3 添字 ↔ 第 1 添字」「第 2 添字 ↔ 第 2 添字」であるため。
    解析的なテンソルと対角でない X・Y で確認。
(b) O の GL(8)×O(8) 軌道の接方向（射影的）の次元と、D(F²) の中立固有空間 210 次元の内訳。
(c) G2 不変 5 次元部分空間 V5 内の族 O_s = (D_s ⊗ 1 ⊗ D_s^{-1}) O, D_s = diag(s,1,…,1)
    （e0·e_a = s e_a, e_a·e_a = −e0/s）がすべて周期 2 点であること（= 対称性の軌道）。
(d) V5 内で O のまわりの中立面上の円（半径 0.02, 72 方向）から出発し 4×10^5 ステップ反復、
    終点を Newton で厳密な周期 2 点に磨き、その s を読む。O の軌道 {O_s} への距離も記録。
(e) φ の流れの通る直線 x1 = x2 = −x3（第 1・第 2 添字の入れ替えで不変）と {O_s} の交点は O だけ。
乱数なし。
"""
import itertools

import numpy as np

from cmp_ops_common_v0 import cd_table, op_tri, proj_dist, linearize, su3_f
from cmp_ops_phi_to_octonion_flow_E_v0 import basis_v5, reduced_coeffs

OUT = "results/cmp_ops_phi_to_octonion_family_E_v0.txt"
_lines = []


def log(s=""):
    print(s, flush=True)
    _lines.append(s)


def act(X, Y, T):
    Z = np.linalg.inv(X).T
    return np.einsum("ia,jb,kc,abc->ijk", X, Y, Z, T)


def jac_normalized(T):
    P = op_tri(T)
    nP = np.linalg.norm(P)
    u = (P / nP).ravel()
    n = T.size
    L = np.zeros((n, n))
    for m in range(n):
        d = np.zeros(n)
        d[m] = 1.0
        L[:, m] = linearize(op_tri, T, d.reshape(T.shape)).ravel()
    return (L - np.outer(u, u @ L)) / nP, P / nP


def main():
    O = cd_table(8)
    On = O / np.linalg.norm(O)

    # (a)
    i, j, k = np.indices((8, 8, 8))
    Tg = np.sin(1 + i + 2 * j + 3 * k) + 0.5 * su3_f()
    X = np.eye(8) + np.triu(np.ones((8, 8)), 1) * 0.3
    th = 0.7
    Y = np.eye(8)
    Y[2, 2] = Y[5, 5] = np.cos(th)
    Y[2, 5], Y[5, 2] = -np.sin(th), np.sin(th)
    lhs, rhs = op_tri(act(X, Y, Tg)), act(X, Y, op_tri(Tg))
    log("(a) symmetry of Tri: T -> (X ⊗ Y ⊗ X^{-T}) T,  X in GL(8), Y in O(8)")
    log(f"    analytic test tensor sin(1+i+2j+3k)+su3/2, X = 1 + 0.3·(strict upper ones), Y = rotation(2,5;0.7)")
    log(f"    |Tri(gT) - g Tri(T)| / |Tri(gT)| = {np.linalg.norm(lhs - rhs) / np.linalg.norm(lhs):.1e}")
    Yb = np.eye(8) + np.triu(np.ones((8, 8)), 1) * 0.3
    lhs2, rhs2 = op_tri(act(X, Yb, Tg)), act(X, Yb, op_tri(Tg))
    log(f"    control (Y non-orthogonal): relative difference = {np.linalg.norm(lhs2 - rhs2) / np.linalg.norm(lhs2):.2f}")
    Z = np.linalg.inv(X).T
    lhs3 = op_tri(np.einsum("ia,jb,kc,abc->ijk", X, np.eye(8), X, Tg))
    rhs3 = np.einsum("ia,jb,kc,abc->ijk", X, np.eye(8), X, op_tri(Tg))
    log(f"    control (slot 3 with X instead of X^-T): relative difference = "
        f"{np.linalg.norm(lhs3 - rhs3) / np.linalg.norm(lhs3):.2f}")

    # (b)
    J1, P1 = jac_normalized(On)
    J2, _ = jac_normalized(P1)
    J = J2 @ J1
    gens = []
    for a, b in itertools.product(range(8), repeat=2):
        E = np.zeros((8, 8))
        E[a, b] = 1.0
        gens.append((np.einsum("ia,ajk->ijk", E, On) - np.einsum("ka,ija->ijk", E.T, On)).ravel())
    for a, b in itertools.combinations(range(8), 2):
        E = np.zeros((8, 8))
        E[a, b], E[b, a] = 1.0, -1.0
        gens.append(np.einsum("ja,iak->ijk", E, On).ravel())
    M = np.array(gens).T
    M = M - np.outer(On.ravel(), On.ravel() @ M)
    U, s, _ = np.linalg.svd(M, full_matrices=False)
    r = int(np.sum(s > 1e-9 * s[0]))
    U = U[:, :r]
    log("\n(b) neutral modes of D(F²) at O (full 512-dim space)")
    nul = 512 - np.linalg.matrix_rank(J - np.eye(512), tol=1e-8)
    nul2 = 512 - np.linalg.matrix_rank((J - np.eye(512)) @ (J - np.eye(512)), tol=1e-8)
    log(f"    dim ker(D(F²) - 1) = {nul}, dim ker(D(F²) - 1)² = {nul2} (equal -> no Jordan block)")
    log(f"    GL(8)×O(8) orbit tangent (projective) dim = {r}; |D(F²)u - u| max on it = {np.abs(J @ U - U).max():.1e}")
    log(f"    -> neutral modes not explained by the symmetry: {nul} - {r} = {nul - r}")
    # 中立固有空間の正規直交基底（実）→ 軌道の補空間
    _, sv_, Vt = np.linalg.svd(J - np.eye(512))
    Qn = Vt[sv_ < 1e-8].T  # ker(D(F²) - 1) の正規直交基底
    S = np.linalg.svd(np.hstack([U, Qn]), compute_uv=False)
    log(f"    rank[orbit tangent, neutral eigvecs] = {int(np.sum(S > 1e-8 * S[0]))} (= {nul} if orbit ⊂ neutral)")

    # (c)
    log("\n(c) family O_s = (D_s ⊗ 1 ⊗ D_s^{-1}) O, D_s = diag(s,1,...,1): e0·e_a = s e_a, e_a·e_a = -e0/s")
    for sv in (0.1, 0.5, 2.0, 10.0, -1.0, -3.0):
        D = np.diag([sv] + [1.0] * 7)
        T = act(D, np.eye(8), O)
        log(f"    s = {sv:+5.1f}: dist(Tri²(O_s), O_s) = {proj_dist(op_tri(op_tri(T)), T):.1e}, "
            f"dist(O_s, O) = {proj_dist(T, O):.4f}, |Tri(O_s)|/|O_s|^3 = "
            f"{np.linalg.norm(op_tri(T)) / np.linalg.norm(T) ** 3:.5f} (s=1: 0.09375; λ is not invariant under GL)")

    # (d)
    B = basis_v5()
    C = reduced_coeffs(B)
    xO = np.einsum("aijk,ijk->a", B, On)

    def F(x):
        y = np.einsum("abcd,a,b,c->d", C, x, x, x, optimize=True)
        return y / np.linalg.norm(y)

    def F2(x):
        return F(F(x))

    def jac5(f, x, h=1e-7):
        Mx = np.zeros((5, 5))
        for q in range(5):
            e = np.zeros(5)
            e[q] = h
            Mx[:, q] = (f(x + e) - f(x - e)) / (2 * h)
        return Mx

    def xs(sv):
        T = act(np.diag([sv] + [1.0] * 7), np.eye(8), O)
        x = np.einsum("aijk,ijk->a", B, T)
        return x / np.linalg.norm(x)

    def s_of(x):  # x1/x2 = s （O_s では T0aa = s, Ta0a = 1）
        return x[1] / x[2]

    def dist_orbit(x):
        # {O_s} への射影距離の最小。距離は |x − (x·y)y|（y = O_s の単位ベクトル）で桁落ちなく測り、
        # log s について格子探索 → 有界 Brent 法（scipy）で磨く。
        from scipy.optimize import minimize_scalar

        def dd(ls):
            y = xs(np.exp(ls))
            return np.linalg.norm(x - (x @ y) * y)

        grid = np.linspace(-2, 2, 401)
        g0 = grid[int(np.argmin([dd(g) for g in grid]))]
        r = minimize_scalar(dd, bounds=(g0 - 0.02, g0 + 0.02), method="bounded", options={"xatol": 1e-13})
        return float(r.fun), float(np.exp(r.x))

    Mj = jac5(F2, xO)
    wv, Vv = np.linalg.eig(Mj)
    neu = np.real(Vv[:, np.abs(wv - 1) < 1e-5])
    neu, _ = np.linalg.qr(neu)
    log("\n(d) ring of 72 starts around O in the neutral plane of V5 (radius 0.02), 4×10^5 steps of F")
    Kn = 72
    ang = np.arange(Kn) * 2 * np.pi / Kn
    Xr = xO[None, :] + 0.02 * (np.cos(ang)[:, None] * neu[:, 0] + np.sin(ang)[:, None] * neu[:, 1])
    Xr /= np.linalg.norm(Xr, axis=1, keepdims=True)
    def run(Xa, n):
        for _ in range(n):
            Ya = np.einsum("abcd,na,nb,nc->nd", C, Xa, Xa, Xa, optimize=True)
            Xa = Ya / np.linalg.norm(Ya, axis=1, keepdims=True)
        return Xa

    # τ = 100 で乗数 1/9 の方向は 9^-50 まで消えている。その時点の族への距離 δ100 から
    # τ^(-1/2) 則 δ(τ) = δ100/√(1 + c(τ−100)δ100²)（c = 512/21）で 4×10^5 ステップ後を予測する。
    Xr = run(Xr, 100)
    d0_orb = [dist_orbit(Xr[q])[0] for q in range(Kn)]
    Xr = run(Xr, 400000 - 100)
    for q in range(Kn):
        x = Xr[q].copy()
        dO = np.sqrt(max(0.0, 1 - (x @ xO) ** 2))
        dorb, sm = dist_orbit(x)
        for _ in range(50):
            rr = np.concatenate([F2(x) - x, [x @ x - 1]])
            Jm = np.vstack([jac5(F2, x) - np.eye(5), 2 * x[None, :]])
            dx = np.linalg.lstsq(Jm, -rr, rcond=None)[0]
            x = x + dx
            if np.linalg.norm(dx) < 1e-14:
                break
        dpol, spol = dist_orbit(x)
        c_ = 512 / 21
        pred = d0_orb[q] / np.sqrt(1 + c_ * (4e5 - 100) * d0_orb[q] ** 2)
        log(f"    angle {np.degrees(ang[q]):5.1f}°: δ(τ=100) = {d0_orb[q]:.2e}, "
            f"predicted δ(4e5) = {pred:.3e}; dist to O = {dO:.3e}, dist to orbit {{O_s}} = {dorb:.3e} "
            f"(s = {sm:.4f}); Newton-polished period-2 point: residual {np.linalg.norm(F2(x) - x):.0e}, "
            f"s = x1/x2 = {s_of(x):.4f}, dist to orbit = {dpol:.0e}")

    # (e)
    log("\n(e) the φ-flow line x1 = x2 = -x3 meets the orbit {O_s} only at s = 1 (O_s has x1/x2 = s)")
    for sv in (0.5, 1.0, 2.0):
        x = xs(sv)
        log(f"    s = {sv}: x = {np.array2string(x, precision=6)}")

    # (f) 周期 2 点の曲線を Newton 法でたどり、成分を読む（O_s の形になっているかの独立確認）
    log("\n(f) continuation of the period-2 curve through O in V5 (Newton with constraint x1 + x3 = t)")
    log("    entries scaled so that T_a0a = 1: [T_000, T_0aa, T_a0a, T_aa0, φ-coefficient], and T_0aa·T_aa0")
    sc = np.array([1, 1 / np.sqrt(7), 1 / np.sqrt(7), 1 / np.sqrt(7), 1 / np.sqrt(42)])
    for sign in (1, -1):
        x = xO.copy()
        for t in np.arange(0.0, 0.67, 0.12) * sign:
            for _ in range(80):
                rr = np.concatenate([F2(x) - x, [x @ x - 1, x[1] + x[3] - t]])
                Jm = np.vstack([jac5(F2, x) - np.eye(5), 2 * x[None, :], np.array([[0, 1, 0, 1, 0]])])
                dx = np.linalg.lstsq(Jm, -rr, rcond=None)[0]
                x = x + dx
                if np.linalg.norm(dx) < 1e-14:
                    break
            e = x * sc
            e = e / e[2]
            log(f"    t = {t:+.2f}: residual {np.linalg.norm(F2(x) - x):.0e}, entries "
                f"{np.array2string(e, precision=6)}, T_0aa·T_aa0 = {e[1] * e[3]:+.6f}")

    with open(OUT, "w") as f:
        f.write("\n".join(_lines) + "\n")


if __name__ == "__main__":
    main()
