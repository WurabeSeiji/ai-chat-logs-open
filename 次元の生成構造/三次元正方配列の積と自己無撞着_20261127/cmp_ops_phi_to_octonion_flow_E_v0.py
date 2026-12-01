#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
速報 E 用：φ（G2 3 形式）から八元数の積表への流れの行き先。

(a) 八元数の積表 O は正規化 Tri の周期 2 軌道（O → Tri(O)/|Tri(O)| → O）であることの確認。
(b) G2 不変テンソルの 5 次元部分空間 V5 の正規直交基底
      B0 = e000, B1 = Σ_a e(0,a,a)/√7, B2 = Σ_a e(a,0,a)/√7, B3 = Σ_a e(a,a,0)/√7, B4 = φ8/√42
    を作り、Tri を V5 上の 3 次多項式写像（係数 C[a,b,c,d] = <B_d, Tri(B_a,B_b,B_c)>）に落とす。
    全空間の Tri と一致することを確かめる。
(c) 2 ステップ写像 F² （F(T) = Tri(T)/|Tri(T)|）の O における接写像の固有値。
    全空間 512 次元と、V5 に制限したもの。SO(8) 軌道の接方向（14 次元）を分けて数える。
(d) φ8 + ε·(O − φ8) から純粋 Tri で長時間反復し、{O, Tri O} への距離の縮み方を見る。
    全空間で 10^5 ステップ、V5 の多項式写像で 10^7 ステップ。局所べき指数 d log d / d log τ を記録。
乱数なし。正規化は毎ステップの |Tri(T)| による割り算（速報 D と同じ反復）だけ。
"""
import itertools
import time

import numpy as np

from cmp_ops_common_v0 import cd_table, op_tri, proj_dist, linearize
from cmp_ops_g2_phi_spectrum_v0 import g2_phi

OUT = "results/cmp_ops_phi_to_octonion_flow_E_v0.txt"
_lines = []


def log(s=""):
    print(s, flush=True)
    _lines.append(s)


def basis_v5():
    B = np.zeros((5, 8, 8, 8))
    B[0, 0, 0, 0] = 1.0
    for a in range(1, 8):
        B[1, 0, a, a] = 1.0
        B[2, a, 0, a] = 1.0
        B[3, a, a, 0] = 1.0
    B[1:4] /= np.sqrt(7)
    B[4, 1:, 1:, 1:] = g2_phi()
    B[4] /= np.linalg.norm(B[4])
    return B


def tri3(X, Y, Z):
    return np.einsum("ipq,qjr,rpk->ijk", X, Y, Z, optimize=True)


def reduced_coeffs(B):
    n = len(B)
    C = np.zeros((n, n, n, n))
    for a, b, c in itertools.product(range(n), repeat=3):
        P = tri3(B[a], B[b], B[c])
        C[a, b, c] = [np.vdot(B[d], P) for d in range(n)]
    return C


def red_tri(C, x):
    return np.einsum("abcd,a,b,c->d", C, x, x, x)


def jac_normalized(T):
    """F(T) = Tri(T)/|Tri(T)| の T（|T|=1）における接写像（512×512）。"""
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


def so8_tangent(O):
    vs = []
    for a, b in itertools.combinations(range(8), 2):
        X = np.zeros((8, 8))
        X[a, b], X[b, a] = 1.0, -1.0
        v = (np.einsum("ia,ajk->ijk", X, O) + np.einsum("ja,iak->ijk", X, O)
             + np.einsum("ka,ija->ijk", X, O))
        vs.append(v.ravel())
    M = np.array(vs).T
    U, s, _ = np.linalg.svd(M, full_matrices=False)
    r = int(np.sum(s > 1e-9 * s[0]))
    return U[:, :r]


def main():
    O = cd_table(8)
    On = O / np.linalg.norm(O)
    TO = op_tri(On)
    TOn = TO / np.linalg.norm(TO)
    log("(a) period-2 orbit of the octonion table under normalized Tri")
    log(f"    |O| = {np.linalg.norm(O):.6f}, cos(O, Tri O) = {np.vdot(On, TOn):+.6f}, "
        f"dist(Tri² O, O) = {proj_dist(op_tri(TOn), O):.2e}")

    B = basis_v5()
    G = np.einsum("aijk,bijk->ab", B, B)
    C = reduced_coeffs(B)
    xO = np.einsum("aijk,ijk->a", B, On)
    log("\n(b) G2-invariant subspace V5 (orthonormal basis B0..B4)")
    log(f"    Gram - I max = {np.abs(G - np.eye(5)).max():.1e}")
    log(f"    O/|O| in V5: x = {np.array2string(xO, precision=6)}, residual outside V5 = "
        f"{np.linalg.norm(On - np.einsum('a,aijk->ijk', xO, B)):.1e}")
    errs = []
    for t in np.linspace(0.1, 0.9, 5):
        x = np.array([1.0, t, -t * t, 0.3, 1 - t])
        Tf = op_tri(np.einsum("a,aijk->ijk", x, B))
        Tr = np.einsum("a,aijk->ijk", red_tri(C, x), B)
        errs.append(np.linalg.norm(Tf - Tr) / np.linalg.norm(Tf))
    log(f"    reduced cubic map vs full Tri on V5 (5 test points): max rel. error = {max(errs):.1e}")
    log(f"    Tri(x_O) in V5 = {np.array2string(red_tri(C, xO) / np.linalg.norm(red_tri(C, xO)), precision=6)}")

    # (c) 接写像
    log("\n(c) tangent map of the 2-step map F² at O (F(T) = Tri(T)/|Tri(T)|)")
    t0 = time.time()
    J1, P1 = jac_normalized(On)
    J2_, P2 = jac_normalized(P1)
    J = J2_ @ J1
    log(f"    built 512×512 Jacobians in {time.time() - t0:.1f}s; dist(F²(O), O) = {proj_dist(P2, On):.1e}")
    ev = np.linalg.eigvals(J)
    mod = np.abs(ev)
    order = np.argsort(-mod)
    ev = ev[order]
    mod = mod[order]
    # 重複度をまとめて表示
    groups = []
    for v in ev:
        for g in groups:
            if abs(g[0] - v) < 1e-6:
                g[1] += 1
                break
        else:
            groups.append([v, 1])
    log("    full space (512): eigenvalues of D(F²) grouped (value ×multiplicity), by modulus:")
    for v, m in groups:
        if abs(v) > 1e-9:
            vs = f"{v.real:+.6f}" if abs(v.imag) < 1e-9 else f"{v.real:+.6f}{v.imag:+.6f}i"
            log(f"      μ = {vs}  |μ| = {abs(v):.6f}  ×{m}")
    nz = int(np.sum(mod <= 1e-9))
    log(f"      μ = 0  ×{nz}")
    log(f"    count |μ| > 1+1e-9: {int(np.sum(mod > 1 + 1e-9))}, |μ| = 1 (±1e-9): "
        f"{int(np.sum(np.abs(mod - 1) <= 1e-9))}, 0 < |μ| < 1: {int(np.sum((mod < 1 - 1e-9) & (mod > 1e-9)))}")
    U = so8_tangent(On)
    JU = J @ U
    log(f"    SO(8)-orbit tangent at O: dim = {U.shape[1]} (= 28 - dim G2 = 14 expected); "
        f"|D(F²)u - u| max over this span = {np.abs(JU - U).max():.1e}")
    Q = B.reshape(5, -1).T
    JV = Q.T @ J @ Q
    log(f"    V5 invariant under D(F²): |(1-QQᵀ) J Q| = {np.linalg.norm(J @ Q - Q @ JV):.1e}")
    evv = np.linalg.eigvals(JV)
    evv = evv[np.argsort(-np.abs(evv))]
    log("    restricted to V5: " + ", ".join(
        f"{v.real:+.6f}" + ("" if abs(v.imag) < 1e-9 else f"{v.imag:+.6f}i") for v in evv))
    # V5 の固有ベクトル
    w, Vv = np.linalg.eig(JV)
    for k in np.argsort(-np.abs(w)):
        vec = np.real_if_close(Vv[:, k])
        log(f"      μ = {np.real_if_close(w[k]):+.6f}: eigvec in (B0..B4) = {np.array2string(np.real(vec), precision=4)}")

    # (d) 長時間反復
    phi8 = np.zeros((8, 8, 8))
    phi8[1:, 1:, 1:] = g2_phi()
    unit = O - phi8
    log("\n(d) long iteration from φ8/|φ8| + ε·unit/|unit| (unit = O - φ8), pure normalized Tri")
    log("    distance d = min(dist to O, dist to Tri O); local exponent p = d log d / d log τ")
    checkpoints = [10, 30, 100, 300, 1000, 3000, 10000, 30000, 100000]
    full_last = {}
    for eps in (1e-3, 1e-1, 0.5):
        T = phi8 / np.linalg.norm(phi8) + eps * unit / np.linalg.norm(unit)
        T /= np.linalg.norm(T)
        log(f"  ε = {eps:g} (full 512-dim space)")
        prev = None
        for s in range(1, checkpoints[-1] + 1):
            P = op_tri(T)
            T = P / np.linalg.norm(P)
            if s in checkpoints:
                d = min(proj_dist(T, O), proj_dist(T, TO))
                x = np.einsum("aijk,ijk->a", B, T)
                out = np.linalg.norm(T - np.einsum("a,aijk->ijk", x, B))
                p = "" if prev is None else f"  p = {np.log(d / prev[1]) / np.log(s / prev[0]):+.3f}"
                log(f"    τ = {s:>6d}: d = {d:.4e}{p}   outside V5 = {out:.1e}")
                prev = (s, d)
        full_last[eps] = np.einsum("aijk,ijk->a", B, T)

    # V5 の多項式写像で 10^7 ステップ
    log("\n  reduced V5 cubic map, to τ = 10^7 (checked against the full-space run at τ = 10^5)")
    xO2 = red_tri(C, xO)
    xO2 /= np.linalg.norm(xO2)

    def dist5(x):
        return min(np.sqrt(max(0.0, 1 - (x @ xO) ** 2)), np.sqrt(max(0.0, 1 - (x @ xO2) ** 2)))

    cps = [10 ** k for k in range(1, 8)] + [3 * 10 ** k for k in range(1, 7)]
    cps = sorted(cps)
    for eps in (1e-3, 1e-1, 0.5):
        T0 = phi8 / np.linalg.norm(phi8) + eps * unit / np.linalg.norm(unit)
        x = np.einsum("aijk,ijk->a", B, T0)
        x /= np.linalg.norm(x)
        log(f"  ε = {eps:g}")
        prev = None
        for s in range(1, cps[-1] + 1):
            y = red_tri(C, x)
            x = y / np.linalg.norm(y)
            if s == 100000:
                log(f"    check τ=1e5: |x_reduced - x_full| = {np.linalg.norm(x - full_last[eps]):.1e}")
            if s in cps:
                d = dist5(x)
                p = "" if prev is None else f"  p = {np.log(d / prev[1]) / np.log(s / prev[0]):+.3f}"
                log(f"    τ = {s:>8d}: d = {d:.4e}{p}   x = {np.array2string(x, precision=6)}")
                prev = (s, d)
    log(f"\n  reference x_O = {np.array2string(xO, precision=6)}, x_TriO = {np.array2string(xO2, precision=6)}")

    with open(OUT, "w") as f:
        f.write("\n".join(_lines) + "\n")


if __name__ == "__main__":
    main()
