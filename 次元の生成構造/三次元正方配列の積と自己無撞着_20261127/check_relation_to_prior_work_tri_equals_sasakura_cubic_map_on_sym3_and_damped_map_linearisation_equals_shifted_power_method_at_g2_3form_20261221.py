#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
2.5 節（先行研究との関係）に書く 2 つの対応を確かめる。乱数は使わない。

(1) 全対称な 3 階テンソルの上で、Tri(T)_ijk = sum T_ipq T_qjr T_rpk は
    Sasakura (arXiv:1005.3088) の式 (7)  R(C)_abc = C_ade C_bdf C_cef と一致する（整数の厳密計算）。
    全対称でないテンソル、全反対称なテンソルではどうなるかも同じ整数計算で記録する。

(2) Lambda^3(R^7) の中の結晶（G2 の 3 形式 x_phi、Tri(x_phi) = x_phi/14）で、
    減衰写像 G_kappa(U) = Norm((1-kappa) U + kappa F(U)) の接方向の乗数と、
    Kolda-Mayo (arXiv:1007.1267) の SS-HOPM  x -> Norm(A x^3 + alpha x) の接方向の乗数が、
    alpha = lambda (1-kappa)/kappa のとき一致し、どちらも 1 - kappa + kappa mu になる
    （mu は F の接方向の乗数）。ヤコビアンは Lambda^3 の正規直交基底の上で、
    Tri の微分（3 次式の厳密な方向微分）から作る。差分は使わない。

(3) Klebanov-Tarnopolsky (arXiv:1611.08915) の式 (1.3) の四面体型の 4 次不変量
    I_tet(T) = sum T_{a1 b1 c1} T_{a1 b2 c2} T_{a2 b1 c2} T_{a2 b2 c1}
    は、対称性のないテンソルでも <T, S(T)> に等しく、その勾配は 4 S(T) である（S は 2.3 節の対称サンドイッチ型）。
    本論文の I_K4 = <T, Tri(T)> とは、Sym^3 で I_K4 = I_tet、Lambda^3 で I_K4 = -I_tet、
    対称性のないテンソルでは一致しない（整数の厳密計算）。

出力: results/check_relation_to_prior_work_tri_equals_sasakura_cubic_map_on_sym3_and_damped_map_
      linearisation_equals_shifted_power_method_at_g2_3form_20261221.txt
"""
import itertools
import sys
from pathlib import Path

import numpy as np

BASE = Path(__file__).resolve().parent
OUT = BASE / "results" / (Path(__file__).stem + ".txt")
lines = []


def say(s=""):
    print(s)
    lines.append(s)


def tri(T):
    return np.einsum("ipq,qjr,rpk->ijk", T, T, T)


def sasakura_R(C):
    return np.einsum("ade,bdf,cef->abc", C, C, C)


def dtri(T, V):
    """Tri の T における V 方向の微分（3 項の和、厳密）。"""
    return (np.einsum("ipq,qjr,rpk->ijk", V, T, T) + np.einsum("ipq,qjr,rpk->ijk", T, V, T)
            + np.einsum("ipq,qjr,rpk->ijk", T, T, V))


# ---------------------------------------------------------------- (1)
say("(1) Tri and the cubic map R(C)_abc = C_ade C_bdf C_cef of Sasakura, Eq. (7): exact integers")
for N in (3, 4, 5):
    G = np.zeros((N, N, N), dtype=object)
    for i, j, k in itertools.product(range(N), repeat=3):
        G[i, j, k] = int((i + 1) * (j + 2) ** 2 + 3 * (k + 1) * (i + 2) - 5 * j * k + (i * j * k) % 7 - 4)
    perms = list(itertools.permutations(range(3)))
    sym = sum(np.transpose(G, p) for p in perms)                       # 全対称（6 倍のまま、整数）
    sgn = {(0, 1, 2): 1, (1, 2, 0): 1, (2, 0, 1): 1, (0, 2, 1): -1, (2, 1, 0): -1, (1, 0, 2): -1}
    alt = sum(sgn[p] * np.transpose(G, p) for p in perms)              # 全反対称（6 倍のまま、整数）
    for name, T in (("totally symmetric", sym), ("generic (no symmetry)", G), ("totally antisymmetric", alt)):
        a, b = tri(T), sasakura_R(T)
        d_minus = max(abs(int(x)) for x in (a - b).ravel())
        d_plus = max(abs(int(x)) for x in (a + b).ravel())
        m = max(abs(int(x)) for x in a.ravel())
        say("  N=%d  %-24s max|Tri|=%-14d max|Tri-R|=%-14d max|Tri+R|=%d" % (N, name, m, d_minus, d_plus))
say("  -> on totally symmetric tensors Tri = R exactly; on totally antisymmetric tensors Tri = -R exactly;")
say("     for a tensor without symmetry the two maps differ.")
say()

# ---------------------------------------------------------------- (2)
say("(2) Linearisation of the damped map G_kappa and of SS-HOPM at the G2 3-form in Lambda^3(R^7)")
N = 7
phi = np.zeros((N, N, N))
for (a, b, c) in [(1, 2, 3), (1, 4, 5), (1, 7, 6), (2, 4, 6), (2, 5, 7), (3, 4, 7), (3, 6, 5)]:
    for p, s in (((a, b, c), 1), ((b, c, a), 1), ((c, a, b), 1), ((a, c, b), -1), ((c, b, a), -1), ((b, a, c), -1)):
        phi[p[0] - 1, p[1] - 1, p[2] - 1] = s
x = phi / np.linalg.norm(phi)
lam = float(np.sum(x * tri(x)))
say("  ||Tri(x) - lambda x|| = %.3e,  lambda = %.15f  (1/14 = %.15f)" % (np.linalg.norm(tri(x) - lam * x), lam, 1 / 14))

# Lambda^3(R^7) の正規直交基底（35 本）
basis = []
for i, j, k in itertools.combinations(range(N), 3):
    E = np.zeros((N, N, N))
    for p, s in (((i, j, k), 1), ((j, k, i), 1), ((k, i, j), 1), ((i, k, j), -1), ((k, j, i), -1), ((j, i, k), -1)):
        E[p] = s
    basis.append(E / np.sqrt(6))
B = np.array([e.ravel() for e in basis])                               # 35 x 343
xv = B @ x.ravel()
# D Tri を Lambda^3 の上の 35 x 35 行列に
D = np.array([B @ dtri(x, e).ravel() for e in basis]).T
say("  D Tri on Lambda^3 is symmetric: max|D - D^T| = %.3e;  D x = 3 lambda x: %.3e"
    % (np.abs(D - D.T).max(), np.linalg.norm(D @ xv - 3 * lam * xv)))
P = np.eye(35) - np.outer(xv, xv)                                      # 接空間への射影
JF = P @ D / lam                                                       # F = Tri/||Tri|| のヤコビアン（lambda > 0）
mu = np.sort(np.linalg.eigvalsh((JF + JF.T) / 2))
vals, counts = np.unique(np.round(mu, 9), return_counts=True)
say("  tangent multipliers mu of F (value: multiplicity; the 0 of multiplicity 1 is the radial direction): "
    + ", ".join("%g: %d" % (v, c) for v, c in zip(vals, counts)))
say("  kappa   alpha=lambda(1-kappa)/kappa   max|eig(J_G) - eig(J_SS)|   max|eig(J_G) - predicted|   eigenvalues of J_G on the tangent space (value: multiplicity)")
radial = int(np.argmin(np.abs(mu)))
mu_t = np.delete(mu, radial)                                           # 接空間の 34 個
for kappa in (1.0, 0.9, 0.75, 0.5, 0.25, 0.1):
    alpha = lam * (1 - kappa) / kappa
    # G_kappa: U -> Norm((1-kappa) U + kappa F(U));  x は固定点、ヤコビアンは P((1-kappa) I + kappa JF)
    JG = P @ ((1 - kappa) * np.eye(35) + kappa * JF)
    # SS-HOPM (Kolda-Mayo (4.10)) : J = [(m-1)(A x^{m-2} - lambda x x^T) + alpha (I - x x^T)] / (lambda + alpha),
    # ここで (m-1) A x^{m-2} = D Tri（Lambda^3 の上、m = 4）
    JS = (D - 3 * lam * np.outer(xv, xv) + alpha * P) / (lam + alpha)
    eg = np.sort(np.linalg.eigvalsh((JG + JG.T) / 2))
    es = np.sort(np.linalg.eigvalsh((JS + JS.T) / 2))
    pred = np.sort(np.concatenate(([0.0], 1 - kappa + kappa * mu_t)))
    v, c = np.unique(np.round(1 - kappa + kappa * mu_t, 9), return_counts=True)
    say("  %-6g  %-28.12f  %-27.3e  %-26.3e  %s" % (kappa, alpha, np.abs(eg - es).max(), np.abs(eg - pred).max(),
                                                  ", ".join("%g: %d" % (a_, c_) for a_, c_ in zip(v, c))))
say("  -> the two Jacobians have the same eigenvalues: 0 in the radial direction and 1 - kappa + kappa mu on the tangent space.")
say("     Inside Lambda^3(R^7) the 3-form has mu = 1 (7 directions, the SO(7) orbit: 21 - 14 = 7, neutral) and mu = -5/3 (27 directions).")
say("     No mu exceeds 1, so in the classification of Kolda and Mayo (Definition 3.4) the projected Hessian is negative")
say("     semidefinite (zero only along the orbit). The unshifted iteration (kappa = 1, S-HOPM) has the multiplier -5/3")
say("     and does not attract; the damped map attracts transversally to the orbit exactly for kappa < 3/4,")
say("     i.e. for a shift alpha > lambda/3 = %.12f." % (lam / 3))

# ---------------------------------------------------------------- (3)
say()
say("(3) Tetrahedral quartic invariant of Klebanov and Tarnopolsky, Eq. (1.3), against <T,S(T)> and I_K4 = <T,Tri(T)>: exact integers")


def S_map(T):
    return np.einsum("ipq,rjq,rpk->ijk", T, T, T)


def I_tet(T):
    return int(np.einsum("abc,ade,fbe,fdc->", T, T, T, T))


def grad_I_tet(T):
    """I_tet の勾配（4 つの因子それぞれについての微分の和、厳密）。"""
    return (np.einsum("ade,fbe,fdc->abc", T, T, T) + np.einsum("abc,fbe,fdc->ade", T, T, T)
            + np.einsum("abc,ade,fdc->fbe", T, T, T) + np.einsum("abc,ade,fbe->fdc", T, T, T))


for N in (3, 4, 5):
    G = np.zeros((N, N, N), dtype=object)
    for i, j, k in itertools.product(range(N), repeat=3):
        G[i, j, k] = int((i + 1) * (j + 2) ** 2 + 3 * (k + 1) * (i + 2) - 5 * j * k + (i * j * k) % 7 - 4)
    perms = list(itertools.permutations(range(3)))
    sym = sum(np.transpose(G, q) for q in perms)
    sgn = {(0, 1, 2): 1, (1, 2, 0): 1, (2, 0, 1): 1, (0, 2, 1): -1, (2, 1, 0): -1, (1, 0, 2): -1}
    alt = sum(sgn[q] * np.transpose(G, q) for q in perms)
    for name, T in (("totally symmetric", sym), ("generic (no symmetry)", G), ("totally antisymmetric", alt)):
        it = I_tet(T)
        iS = int(np.sum(T * S_map(T)))
        iK = int(np.sum(T * tri(T)))
        dg = max(abs(int(x)) for x in (grad_I_tet(T) - 4 * S_map(T)).ravel())
        say("  N=%d  %-24s I_tet=%-22d I_tet-<T,S(T)>=%-3d max|grad I_tet - 4 S(T)|=%-3d I_K4-I_tet=%-22d I_K4+I_tet=%d"
            % (N, name, it, it - iS, dg, iK - it, iK + it))
say("  -> I_tet = <T,S(T)> and grad I_tet = 4 S(T) for every tensor, also without symmetry;")
say("     I_K4 = I_tet on totally symmetric tensors, I_K4 = -I_tet on totally antisymmetric tensors, and they differ otherwise.")

OUT.parent.mkdir(exist_ok=True)
OUT.write_text("\n".join(lines) + "\n")
print("saved:", OUT.name, file=sys.stderr)
