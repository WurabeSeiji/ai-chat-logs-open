#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Hexagon 論文 実験 6（第 1 部）：54 次元の反ヤコビ平坦結晶 SU(5) ⊕ 3·(5+5̄) の線形安定性
（純粋な Tri と κ 結合、Λ³ の中、乱数なし）。

初期値：U* = T/|T|、T = x f_su(5) + y T_{su(5)∧V∧V}、x/y = −3/5（su(8) の切り詰め、速報 F と同じ構成を独立に実装）。
写像：  純粋な Tri：F(U) = Tri(U)/|Tri(U)|。
        κ 結合（速報 D の規約 A）：G_κ(U) = Norm((1−κ) U + κ F(U))。U* は λ > 0 の固定点なので F(U*) = U*、G_κ(U*) = U*。
線形化：Λ³ の上で Tri は I_K4/4 の勾配なので、DTri は対称。接空間（U* に直交する Λ³ の部分）での F の乗数 μ は、
        L(v) = P (DTri_{U*}(v)) / λ（P は Λ³ への射影と U* 成分の除去）の固有値。G_κ の乗数は 1 − κ + κ μ。
        したがって G_κ で U* が線形安定 ⇔ すべての μ について −1 < 1 − κ + κμ < 1 ⇔ μ_max < 1 かつ κ < 2/(1 − μ_min)。
        （μ = 1 の方向は対称性 O(54) の軌道の接方向で、中立。）
計算：  μ_max と μ_min を ARPACK（scipy.sparse.linalg.eigsh、決定論的な初期ベクトル）で求める。
"""
import sys
import time

import numpy as np
from scipy.sparse.linalg import LinearOperator, eigsh

OUT = "results/hexagon_exp6_54d_kappa_v0.txt"
_lines = []


def log(s=""):
    print(s, flush=True)
    _lines.append(str(s))


def su5_generators():
    gens = []
    for i in range(5):
        for j in range(i + 1, 5):
            A = np.zeros((5, 5), dtype=complex)
            A[i, j], A[j, i] = 0.5, -0.5
            gens.append(A)
            B = np.zeros((5, 5), dtype=complex)
            B[i, j], B[j, i] = 0.5j, 0.5j
            gens.append(B)
    for k in range(1, 5):
        D = np.zeros((5, 5), dtype=complex)
        v = 1.0 / np.sqrt(2.0 * k * (k + 1))
        D[:k, :k] = np.diag([1j * v] * k)
        D[k, k] = -1j * k * v
        gens.append(D)
    return gens


def build_54(x=-0.6, y=1.0):
    gens = su5_generators()
    f = np.zeros((24, 24, 24))
    for a in range(24):
        for b in range(24):
            C = gens[a] @ gens[b] - gens[b] @ gens[a]
            for c in range(24):
                f[a, b, c] = -2.0 * np.real(np.trace(C @ gens[c]))

    def real10(M):
        R = np.zeros((10, 10))
        R[:5, :5], R[:5, 5:], R[5:, :5], R[5:, 5:] = M.real, -M.imag, M.imag, M.real
        return R
    R10 = [real10(g) for g in gens]
    T = np.zeros((54, 54, 54))
    T[:24, :24, :24] = x * f
    for cp in range(3):
        o = 24 + 10 * cp
        for a in range(24):
            M = -y * R10[a]
            T[a, o:o + 10, o:o + 10] = M
            T[o:o + 10, o:o + 10, a] = M
            T[o:o + 10, a, o:o + 10] = -M
    return T / np.linalg.norm(T)


def sandwich(A, B, C):
    """Σ_p A_p B_j C_p をスライス（M_j = T[:, j, :]）で計算し、テンソルで返す（BLAS の行列積）。"""
    Am, Bm, Cm = (X.transpose(1, 0, 2) for X in (A, B, C))   # (j, i, k)
    BC = np.matmul(Bm[:, None], Cm[None, :])                   # (j, p, i, k) = B_j C_p
    out = np.einsum("pil,jplk->jik", Am, BC, optimize=True)    # Σ_p A_p (B_j C_p)
    return out.transpose(1, 0, 2)


def tri(T):
    return sandwich(T, T, T)


def dtri(U, V):
    return sandwich(V, U, U) + sandwich(U, V, U) + sandwich(U, U, V)


def antisym(T):
    return (T - T.transpose(1, 0, 2) + T.transpose(1, 2, 0) - T.transpose(2, 1, 0) + T.transpose(2, 0, 1)
            - T.transpose(0, 2, 1)) / 6


def main():
    t0 = time.time()
    U = build_54()
    P = tri(U)
    lam = float(np.vdot(P, U))
    log("Experiment 6a: linear stability of the 54-dim anti-Jacobi flat crystal SU(5)+3(5+5bar) (no random numbers)")
    log(f"   antisymmetry error {np.max(np.abs(U - antisym(U))):.1e}; Tri(U*) = lambda U*, lambda = {lam:.15f} (1/162 = {1/162:.15f}),"
        f" residual {np.linalg.norm(P - lam * U):.1e}")
    n = U.size

    def L(v):
        V = antisym(v.reshape(U.shape))
        V = V - np.vdot(V, U) * U
        W = antisym(dtri(U, V)) / lam
        W = W - np.vdot(W, U) * U
        return W.ravel()

    op = LinearOperator((n, n), matvec=L, dtype=float)
    v0 = antisym(np.sin(np.arange(n, dtype=float) * 0.7 + 0.3).reshape(U.shape)).ravel()
    # L が対称であること（Rayleigh 商が μ_max の下界になる根拠）を、決まった 2 本のベクトルで確かめる
    w0 = antisym(np.cos(np.arange(n, dtype=float) * 1.3 + 0.1).reshape(U.shape)).ravel()
    a, b = float(np.dot(w0, L(v0))), float(np.dot(v0, L(w0)))
    log(f"   symmetry check of L on Lambda^3: <w, L v> = {a:.15e}, <v, L w> = {b:.15e}, relative difference {abs(a - b) / abs(a):.1e}")
    res = {}
    for which in ("LA", "SA"):
        w, _ = eigsh(op, k=8, which=which, v0=v0, tol=1e-10, maxiter=2000)
        res[which] = np.sort(w)
        log(f"   Lambda^3 tangent multipliers mu of pure Tri, {which} (8): {np.round(res[which], 9).tolist()}")
    mu_max, mu_min = res["LA"].max(), res["SA"].min()
    log(f"   mu_max = {mu_max:.9f}, mu_min = {mu_min:.9f}")
    if mu_max < 1 + 1e-8:
        kap = 2 / (1 - mu_min)
        log(f"   -> under kappa coupling G_kappa, U* is linearly stable inside Lambda^3 for 0 < kappa < 2/(1 - mu_min) = {kap:.9f}"
            f"  (mu = 1 directions, if any, are neutral)")
    else:
        log("   -> mu_max > 1: unstable for every kappa")
    log(f"   elapsed {time.time() - t0:.0f} s")
    with open(OUT, "w", encoding="utf-8") as fh:
        fh.write("\n".join(_lines) + "\n")


if __name__ == "__main__":
    sys.exit(main())
