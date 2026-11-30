#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
テンソル全体の最大不安定方向は「単位元を持ち込む方向」か（Claude Code）

リー代数結晶 U = f/||f|| の接空間ヤコビアン P·DTri/λ·P の、テンソル全体での上位固有ベクトルが、
「単位元型」の部分空間 span{ v_a δ_bc, δ_ac v_b, δ_ab v_c }（3N 次元。乗積表に e·x = x 型の成分を足す方向）
にどれだけ含まれるかを測る。
  小さい代数（su(2), su(3), so(5), su(4)）：全ヤコビアンを直接作り、全スペクトルと各固有空間の割合を出す。
  E8：cmp_ops_e8_fullspace_spectrum_v0 の疎な方向微分と ARPACK で上位固有ベクトルを求めて割合を出す。
乱数なし。
"""
import collections
import time

import numpy as np
from scipy.sparse.linalg import LinearOperator, eigs

from cmp_ops_common_v0 import linearize, op_tri
from cmp_ops_e8_fullspace_spectrum_v0 import make_ops


def su_n(n):
    Ts = []
    for i in range(n):
        for j in range(i + 1, n):
            A = np.zeros((n, n), complex); A[i, j] = A[j, i] = 1; Ts.append(A / 2)
            B = np.zeros((n, n), complex); B[i, j] = -1j; B[j, i] = 1j; Ts.append(B / 2)
    for k in range(1, n):
        D = np.zeros((n, n), complex); D[:k, :k] = np.eye(k); D[k, k] = -k
        Ts.append(D / np.sqrt(2 * k * (k + 1)))
    d = len(Ts)
    f = np.zeros((d, d, d))
    for a in range(d):
        for b in range(d):
            C = Ts[a] @ Ts[b] - Ts[b] @ Ts[a]
            for c in range(d):
                f[a, b, c] = np.real(-2j * np.trace(C @ Ts[c]))
    return f


def so_n(n):
    Ls = []
    for i in range(n):
        for j in range(i + 1, n):
            L = np.zeros((n, n)); L[i, j] = 1; L[j, i] = -1; Ls.append(L / np.sqrt(2))
    d = len(Ls)
    f = np.zeros((d, d, d))
    for a in range(d):
        for b in range(d):
            C = Ls[a] @ Ls[b] - Ls[b] @ Ls[a]
            for c in range(d):
                f[a, b, c] = -np.trace(C @ Ls[c])
    return f


def unit_basis(N):
    I = np.eye(N)
    B = []
    for a in range(N):
        e = np.zeros(N); e[a] = 1
        B += [np.einsum("a,bc->abc", e, I).ravel(), np.einsum("b,ac->abc", e, I).ravel(),
              np.einsum("c,ab->abc", e, I).ravel()]
    Q, _ = np.linalg.qr(np.array(B).T)
    return Q


def dense_case(name, f, log, nshow=6):
    t = time.time()
    N = f.shape[0]
    U = f / np.linalg.norm(f)
    n = U.size
    lam = float(np.vdot(op_tri(U), U))
    J = np.zeros((n, n))
    for a in range(n):
        d = np.zeros(n); d[a] = 1
        J[:, a] = linearize(op_tri, U, d.reshape(U.shape)).ravel() / lam
    u = U.ravel()
    Pt = np.eye(n) - np.outer(u, u)
    ev, EV = np.linalg.eig(Pt @ J @ Pt)
    Q = unit_basis(N)
    c = collections.Counter(np.round(ev.real, 6) + 0.0)
    log(f"\n[{name}] dim g = {N}, full dim {n}, max|Im| {np.max(np.abs(ev.imag)):.1e} ({time.time()-t:.0f}s)")
    log("  spectrum: " + ", ".join(f"{v:+.6f}×{m}" for v, m in sorted(c.items(), key=lambda t: -abs(t[0]))))
    for v, m in sorted(c.items(), key=lambda t: -abs(t[0]))[:nshow]:
        idx = np.nonzero(np.abs(ev.real - v) < 1e-6)[0]
        Vq, _ = np.linalg.qr(np.real(EV[:, idx]))
        share = np.linalg.norm(Q.T @ Vq) ** 2 / Vq.shape[1]
        log(f"  μ = {v:+.6f} ×{m:<4d} share in unit-element span (3N dims): {share:.3f}")


def e8_case(log, k=8):
    from tri_loop_part11_e8_crystal_and_lock_v0 import build_e8_compact_structure_constants
    *_, clean = build_e8_compact_structure_constants()
    N = 248
    F = np.zeros((N, N, N))
    for (a, b, c), v in clean.items():
        F[a, b, c] = v
    U = F / np.linalg.norm(F)
    u = U.ravel()
    dtri, _ = make_ops(U)
    lam = float(u @ dtri(u)) / 3.0

    def M(v):
        w = v - u * (u @ v)
        w = dtri(w) / lam
        return w - u * (u @ w)

    t = time.time()
    L = LinearOperator((N ** 3, N ** 3), matvec=M, dtype=float)
    v0 = np.cos(np.arange(N ** 3) * 0.7311 + 0.123)
    vals, vecs = eigs(L, k=k, which="LM", ncv=30, v0=v0, tol=1e-9, maxiter=5000)
    order = np.argsort(-np.abs(vals))
    log(f"\n[E8] full tensor space, top-{k} (ARPACK, {time.time()-t:.0f}s)")
    I = np.eye(N)
    for m in order:
        v = np.real(vecs[:, m]).reshape(N, N, N)
        v /= np.linalg.norm(v)
        # 単位元型成分への射影： v_a δ_bc 型の 3 成分（係数ベクトルは δ の縮約で求め、Gram で直交化）
        x1 = np.einsum("abb->a", v); x2 = np.einsum("aba->b", v); x3 = np.einsum("aab->b", v)
        B = [np.einsum("a,bc->abc", x1, I), np.einsum("b,ac->abc", x2, I), np.einsum("c,ab->abc", x3, I)]
        G = np.array([[np.vdot(p, q) for q in B] for p in B])
        r = np.array([np.vdot(p, v) for p in B])
        share = float(r @ np.linalg.lstsq(G, r, rcond=None)[0])
        log(f"  μ = {vals[m].real:+.6f}  share in unit-element span: {share:.3f}")


def main():
    lines = []

    def log(s=""):
        print(s, flush=True)
        lines.append(s)

    log("=" * 92)
    log("Is the strongest full-space instability the 'unit-element' direction v_a δ_bc ? (Claude Code)")
    log("=" * 92)
    for name, f in [("su(2)", su_n(2)), ("su(3)", su_n(3)), ("so(5)", so_n(5)), ("su(4)", su_n(4))]:
        dense_case(name, f, log)
    e8_case(log)
    open("results/cmp_ops_unit_element_share_v0.txt", "w").write("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
