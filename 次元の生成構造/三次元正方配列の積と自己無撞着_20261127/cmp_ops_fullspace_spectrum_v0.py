#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
リー代数結晶まわりの「テンソル全体」の接空間スペクトル（Claude Code 検算）

目的：速報 A の Schur–Casimir 定理は計量変形（Sym^2(g)）の方向についての結果。
      テンソル全体 R^{N^3}（リー代数でなくなる方向を含む）での安定性を、全ヤコビアンを直接作って確かめる。
内容：
  1. 規格化写像 N(U) = Tri(U)/||Tri(U)|| の結晶 U0 = f/||f|| における接空間ヤコビアン P·DTri/λ·P の全固有値
  2. Tri が完全反対称テンソル空間 Λ^3 を保つかの確認と、Λ^3 に制限したスペクトル
  3. 最大乗数の固有ベクトルの、完全反対称・完全対称・混合型への分解
乱数なし。DTri は 3 次斉次の厳密な方向微分（cmp_ops_common_v0.linearize）。
"""
import collections
import itertools

import numpy as np

from cmp_ops_common_v0 import linearize, op_tri, su2_f, su3_f


def sym_proj(N, anti):
    n = N ** 3
    P = np.zeros((n, n))
    idx = np.arange(n).reshape(N, N, N)
    for p in itertools.permutations(range(3)):
        s = np.linalg.det(np.eye(3)[list(p)]) if anti else 1.0
        P[np.arange(n), np.transpose(idx, p).ravel()] += s / 6
    return P


def fmt(ev):
    c = collections.Counter(np.round(np.real(ev), 6) + 0.0)
    return ", ".join(f"{v:+.6f}×{m}" for v, m in sorted(c.items(), key=lambda t: -abs(t[0])))


def main():
    print("=" * 92)
    print("Full tensor-space tangent spectrum of Tri around Lie-algebra crystals (Claude Code)")
    print("=" * 92)
    for name, f in [("SU(2)", su2_f()), ("SU(3)", su3_f())]:
        N = f.shape[0]
        U = f / np.linalg.norm(f)
        n = U.size
        lam = float(np.vdot(op_tri(U), U))
        J = np.zeros((n, n))
        for a in range(n):
            d = np.zeros(n)
            d[a] = 1.0
            J[:, a] = linearize(op_tri, U, d.reshape(U.shape)).ravel() / lam
        u = U.ravel()
        Pt = np.eye(n) - np.outer(u, u)
        M = Pt @ J @ Pt
        ev, EV = np.linalg.eig(M)
        A, S = sym_proj(N, True), sym_proj(N, False)
        print(f"\n[{name}] N={N}, full dim {n}, λ(unit) = {lam:+.6f}, max|Im μ| = {np.max(np.abs(ev.imag)):.1e}")
        print(f"  full-space spectrum (μ×mult): {fmt(ev)}")
        print(f"  Tri preserves Λ^3 (totally antisymmetric): {np.allclose(M @ A, A @ M @ A, atol=1e-9)}")
        w, V = np.linalg.eigh(A)
        B = V[:, w > 0.5]
        print(f"  spectrum restricted to Λ^3 (dim {B.shape[1]}): {fmt(np.linalg.eigvals(B.T @ M @ B))}")
        k = int(np.argmax(np.abs(ev)))
        v = np.real(EV[:, k])
        v /= np.linalg.norm(v)
        a2, s2 = np.linalg.norm(A @ v) ** 2, np.linalg.norm(S @ v) ** 2
        print(f"  top mode μ = {ev[k].real:+.6f}: antisymmetric {a2:.3f}, symmetric {s2:.3f}, mixed {1 - a2 - s2:.3f}")


if __name__ == "__main__":
    main()
