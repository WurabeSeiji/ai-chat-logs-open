#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
E8 結晶まわりの Tri 接空間スペクトル（Λ³ 内とテンソル全体）を反復法で求める（Claude Code）

速報 A・C の残課題：
  (a) 完全反対称テンソル空間 Λ³（リー括弧の領域、E8 で約 251 万次元）の中で、最大乗数が本当に 7/5（3875 方向）か。
      計量型でない反対称方向に、より大きい乗数がないか。
  (b) テンソル全体 R^{248^3}（約 1525 万次元）での最大乗数とその方向の対称性の型。

方法：
  Tri(A,B,C)_ijk = Σ_{p,q,r} A_ipq B_qjr C_rpk = Tr(A_i B_j C_k),
      A_i = A[i,:,:], B_j = B[:,j,:], C_k = C[:,:,k]。
  結晶 U（疎）での方向微分 DTri_U[δ] = Tri(δ,U,U) + Tri(U,δ,U) + Tri(U,U,δ) の各項を、
  U の積から前もって作った疎行列 W1, W2, W3 との積 1 回ずつで計算する。
  接空間ヤコビアン M = P · DTri/λ · P（P は U への直交補空間への射影）の固有値を ARPACK で求める。
  Λ³ への制限は完全反対称化の射影 S を前後に掛けた S M S で行う。
  まず SU(3) で直接計算（cmp_ops_fullspace_spectrum_v0.py）と照合してから E8 を計算する。
乱数なし（ARPACK の初期ベクトルも決定論的に与える）。
"""
import sys
import time

import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import LinearOperator, eigs


def entries(U, tol=1e-14):
    I, J, K = np.nonzero(np.abs(U) > tol)
    return I, J, K, U[I, J, K]


def build_W(N, xsel, ysel, xkeys, ykeys, row_of, col_of, E):
    """Σ_s x(s) y(s) の形の積を、結合する添字 s ごとにまとめて疎行列にする。"""
    I, J, K, V = E
    comp = {"I": I, "J": J, "K": K}
    xs, ys = comp[xsel], comp[ysel]
    rows, cols, vals = [], [], []
    for s in range(N):
        xi = np.nonzero(xs == s)[0]
        yi = np.nonzero(ys == s)[0]
        if len(xi) == 0 or len(yi) == 0:
            continue
        X = {k: comp[k][xi] for k in xkeys}
        Y = {k: comp[k][yi] for k in ykeys}
        gx, gy = np.meshgrid(np.arange(len(xi)), np.arange(len(yi)), indexing="ij")
        gx, gy = gx.ravel(), gy.ravel()
        r, c = row_of(X, Y, gx, gy), col_of(X, Y, gx, gy)
        rows.append(r)
        cols.append(c)
        vals.append(V[xi][gx] * V[yi][gy])
    rows, cols, vals = np.concatenate(rows), np.concatenate(cols), np.concatenate(vals)
    return sp.csr_matrix((vals, (rows, cols)), shape=(N * N, N * N))


def make_ops(U):
    N = U.shape[0]
    E = entries(U)
    # W1[(p,q),(j,k)] = (B_j C_k)[q,p] = Σ_r U[q,j,r] U[r,p,k]   （x: K==r → q=I, j=J；y: I==r → p=J, k=K）
    W1 = build_W(N, "K", "I", "IJ", "JK",
                 lambda X, Y, gx, gy: Y["J"][gy] * N + X["I"][gx],
                 lambda X, Y, gx, gy: X["J"][gx] * N + Y["K"][gy], E)
    # W2[(q,r),(k,i)] = (C_k A_i)[r,q] = Σ_s U[r,s,k] U[i,s,q]   （x: J==s → r=I, k=K；y: J==s → i=I, q=K）
    W2 = build_W(N, "J", "J", "IK", "IK",
                 lambda X, Y, gx, gy: Y["K"][gy] * N + X["I"][gx],
                 lambda X, Y, gx, gy: X["K"][gx] * N + Y["I"][gy], E)
    # W3[(r,p),(i,j)] = (A_i B_j)[p,r] = Σ_s U[i,p,s] U[s,j,r]   （x: K==s → i=I, p=J；y: I==s → j=J, r=K）
    W3 = build_W(N, "K", "I", "IJ", "JK",
                 lambda X, Y, gx, gy: Y["K"][gy] * N + X["J"][gx],
                 lambda X, Y, gx, gy: X["I"][gx] * N + Y["J"][gy], E)
    W1T, W2T, W3T = W1.T.tocsr(), W2.T.tocsr(), W3.T.tocsr()

    def dtri(d):
        d = d.reshape(N, N, N)
        o1 = (W1T @ d.reshape(N, N * N).T).T.reshape(N, N, N)
        o2 = (W2T @ d.transpose(1, 0, 2).reshape(N, N * N).T).T.reshape(N, N, N).transpose(2, 0, 1)
        o3 = (W3T @ d.transpose(2, 0, 1).reshape(N, N * N).T).T.reshape(N, N, N).transpose(1, 2, 0)
        return (o1 + o2 + o3).ravel()

    return dtri, (W1.nnz, W2.nnz, W3.nnz)


def antisym(v, N):
    T = v.reshape(N, N, N)
    S = (T + T.transpose(1, 2, 0) + T.transpose(2, 0, 1)
         - T.transpose(1, 0, 2) - T.transpose(0, 2, 1) - T.transpose(2, 1, 0)) / 6.0
    return S.ravel()


def sym(v, N):
    T = v.reshape(N, N, N)
    S = (T + T.transpose(1, 2, 0) + T.transpose(2, 0, 1)
         + T.transpose(1, 0, 2) + T.transpose(0, 2, 1) + T.transpose(2, 1, 0)) / 6.0
    return S.ravel()


def analyze(name, f, k=8, ncv=30, log=print):
    t0 = time.time()
    N = f.shape[0]
    U = f / np.linalg.norm(f)
    u = U.ravel()
    dtri, nnz = make_ops(U)
    lam = float(u @ dtri(u)) / 3.0  # DTri_U[U] = 3 Tri(U) = 3 λ U
    log(f"\n[{name}] N={N}, dim={N**3}, λ(unit) = {lam:+.6f}, W nnz = {nnz}, build {time.time()-t0:.1f}s")

    def P(v):
        return v - u * (u @ v)

    def M(v):
        return P(dtri(P(v))) / lam

    v0 = np.cos(np.arange(N ** 3) * 0.7311 + 0.123)  # 決定論的な初期ベクトル
    for label, op in [("Λ³ (totally antisymmetric)", lambda v: antisym(M(antisym(v, N)), N)),
                      ("full tensor space", M)]:
        t1 = time.time()
        L = LinearOperator((N ** 3, N ** 3), matvec=op, dtype=float)
        start = antisym(v0, N) if label.startswith("Λ") else v0
        vals, vecs = eigs(L, k=k, which="LM", ncv=ncv, v0=start, tol=1e-9, maxiter=5000)
        order = np.argsort(-np.abs(vals))
        vals, vecs = vals[order], vecs[:, order]
        log(f"  {label}: top-{k} |μ| ({time.time()-t1:.1f}s)")
        for m in range(k):
            v = np.real(vecs[:, m])
            v /= np.linalg.norm(v)
            a2 = np.linalg.norm(antisym(v, N)) ** 2
            s2 = np.linalg.norm(sym(v, N)) ** 2
            log(f"    μ = {vals[m].real:+.6f}{vals[m].imag:+.1e}i   antisym {a2:.3f}  sym {s2:.3f}  mixed {1-a2-s2:.3f}")


def main():
    lines = []

    def log(s=""):
        print(s, flush=True)
        lines.append(s)

    from cmp_ops_common_v0 import su3_f
    log("=" * 92)
    log("Tri tangent spectra around Lie-algebra crystals: Λ³ and full tensor space (ARPACK)")
    log("=" * 92)
    analyze("SU(3) check vs dense (expect full 3.118846, Λ³ 2.0)", su3_f(), k=6, ncv=24, log=log)
    if "--su3-only" not in sys.argv:
        from tri_loop_part11_e8_crystal_and_lock_v0 import build_e8_compact_structure_constants
        *_, clean = build_e8_compact_structure_constants()
        F = np.zeros((248, 248, 248))
        for (a, b, c), v in clean.items():
            F[a, b, c] = v
        analyze("E8", F, k=8, ncv=30, log=log)
    open("results/cmp_ops_e8_fullspace_spectrum_v0.txt", "w").write("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
