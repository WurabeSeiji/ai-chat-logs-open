#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Hexagon 論文 実験 10：要求する対称性で構造を制限したときの、54 次元の結晶 U* の乗数（乱数なし）。

考え方：八元数の積表 O8 が G2 不変部分空間 V5 の中で引き込み先になるのと同じく、U* も、ある対称性を要求して
構造の側を制限すると、全空間の不安定な向きが制限の外に出て、引き込み先になり得る。ここでは対称性の段階ごとに
不変部分空間 S を作り、(i) Tri(S) ⊂ S を確かめ、(ii) S の中の接方向での純粋な写像の乗数 μ と、
(iii) 規約 A の G_κ で安定な κ の範囲（すべての μ で |1 − κ + κ μ| < 1）を求める。

不変部分空間の候補（基底テンソルを作り、正規直交化する）：
  B_f           ：su(5) の構造定数ブロック f（hhh）
  B_cc (c=1..3) ：同じ複製 c のブロック（a, V_c, V_c）に R10(g_a)（U* と同じ形）、完全反対称化
  B_cd^0, B_cd^1 (c<d)：異なる複製のブロック（a, V_c, V_d）に R10(g_a) と J R10(g_a)（J は C^5 の i 倍の実形）、完全反対称化
段階：
  S_su5       = span{B_f, B_cc, B_cd^0, B_cd^1}（su(5) 不変、10 次元）
  S_su5xS3    = S_su5 の基底を複製の置換 S3 で平均して得る部分
  S_samecopy  = span{B_f, B_cc}（同じ複製のブロックだけ）
  S_plane     = span{B_f, ΣB_cc}（2 ブロックの平面、U* を含む）
各段階で：su(5) 生成元の作用で不変か（数値）、Tri で閉じるか（数値）、乗数。
"""
import itertools
import sys

import numpy as np

import hexagon_exp6_54d_kappa_v0 as m

OUT = "results/hexagon_exp10_54d_symmetry_restricted_v0.txt"
_lines = []


def log(s=""):
    print(s, flush=True)
    _lines.append(str(s))


def real10(M):
    R = np.zeros((10, 10))
    R[:5, :5], R[:5, 5:], R[5:, :5], R[5:, 5:] = M.real, -M.imag, M.imag, M.real
    return R


GENS = m.su5_generators()
R10 = [real10(g) for g in GENS]
J10 = real10(1j * np.eye(5))
F = np.zeros((24, 24, 24))
for a in range(24):
    for b in range(24):
        C = GENS[a] @ GENS[b] - GENS[b] @ GENS[a]
        for c in range(24):
            F[a, b, c] = -2.0 * np.real(np.trace(C @ GENS[c]))


def blk(c):
    return slice(24 + 10 * c, 34 + 10 * c)


def base_f():
    T = np.zeros((54, 54, 54))
    T[:24, :24, :24] = F
    return m.antisym(T)


def base_cd(c, d, use_j):
    T = np.zeros((54, 54, 54))
    for a in range(24):
        M = R10[a] if not use_j else J10 @ R10[a]
        T[a, blk(c), blk(d)] = -M
    return m.antisym(T)


def gen_action(T, a):
    """su(5) の生成元 a の 54 次元表現 X_a（adj ⊕ 3 R10）の 3 脚への作用。"""
    X = np.zeros((54, 54))
    X[:24, :24] = -F[a]            # 随伴（(T_a)_bc = -f_abc の向き）
    for c in range(3):
        X[blk(c), blk(c)] = R10[a]
    return (np.einsum("ia,ajk->ijk", X, T) + np.einsum("ja,iak->ijk", X, T) + np.einsum("ka,ija->ijk", X, T))


def orth(vecs):
    A = np.array([v.ravel() for v in vecs]).T
    Q, R = np.linalg.qr(A)
    keep = np.abs(np.diag(R)) > 1e-10
    return Q[:, keep]


def analyse(name, basis_tensors, U):
    Q = orth(basis_tensors)
    dim = Q.shape[1]
    inv = max(float(np.abs(gen_action(Q[:, i].reshape(54, 54, 54), a)).max()) for i in range(dim) for a in (0, 5, 13, 23))
    # Tri で閉じるか：一般の点 x = Q c で Tri(x) の S への射影の残差
    c = np.sin(np.arange(dim) * 1.3 + 0.4)
    x = (Q @ c).reshape(54, 54, 54)
    P = m.tri(x).ravel()
    leak = float(np.linalg.norm(P - Q @ (Q.T @ P)) / np.linalg.norm(P))
    u = Q.T @ U.ravel()
    contains = float(np.linalg.norm(U.ravel() - Q @ u))
    lam = float(np.vdot(m.tri(U), U))
    # S の中の接方向の乗数：L(v) = P_S P_perp DTri(v)/λ
    Jm = np.zeros((dim, dim))
    for i in range(dim):
        V = Q[:, i].reshape(54, 54, 54)
        V = V - np.vdot(V, U) * U
        W = m.dtri(U, V) / lam
        W = W - np.vdot(W, U) * U
        Jm[:, i] = Q.T @ W.ravel()
    # 接空間（U に直交する S の部分）に制限
    uu = u / np.linalg.norm(u)
    Pt = np.eye(dim) - np.outer(uu, uu)
    w = np.linalg.eigvals(Pt @ Jm @ Pt)
    w = np.sort_complex(w[np.abs(w) > 1e-9])
    log(f"[{name}] dim S = {dim}; su(5)-invariance defect {inv:.1e}; Tri leakage out of S {leak:.1e}; |U* - P_S U*| = {contains:.1e}")
    log(f"   tangent multipliers of F inside S: {[complex(round(z.real, 6), round(z.imag, 6)) if abs(z.imag) > 1e-9 else round(z.real, 6) for z in w]}")
    re = np.real(w[np.abs(np.imag(w)) < 1e-9])
    if len(re) == 0:
        return
    lo, hi = None, None
    # |1 - κ + κ μ| < 1 for all μ  <=>  κ(μ - 1) ∈ (-2, 0)
    if np.all(re < 1 - 1e-9):
        kmax = min(2 / (1 - mu) for mu in re)
        log(f"   => G_kappa (convention A) linearly stable inside S for 0 < kappa < {kmax:.6f}"
            + (" (all multipliers < 1)" if True else ""))
    elif np.all(re > 1 + 1e-9):
        log("   => all multipliers > 1: stable only for some negative kappa")
    else:
        log("   => multipliers on both sides of 1: no real kappa stabilises U* inside S")


def main():
    U = m.build_54()
    log("Experiment 10: 54-dim crystal U* restricted by required symmetry (no random numbers)")
    log(f"   lambda(U*) = {float(np.vdot(m.tri(U), U)):.15f}")
    Bf = base_f()
    Bcc = [base_cd(c, c, False) for c in range(3)]
    pairs = [(0, 1), (0, 2), (1, 2)]
    B0 = [base_cd(c, d, False) for c, d in pairs]
    B1 = [base_cd(c, d, True) for c, d in pairs]
    analyse("su(5)-invariant, all candidates", [Bf] + Bcc + B0 + B1, U)
    # 複製の置換 σ ∈ S3 を 3 脚すべてに作用させ、10 次元の su(5) 不変部分空間の基底を S3 で平均する
    def permute(T, sig):
        idx = np.arange(54)
        for c in range(3):
            idx[24 + 10 * sig[c]:34 + 10 * sig[c]] = np.arange(24 + 10 * c, 34 + 10 * c)
        perm = np.argsort(idx)
        return T[np.ix_(perm, perm, perm)]
    sigs = list(itertools.permutations(range(3)))
    allb = [Bf] + Bcc + B0 + B1
    avg = [sum(permute(T, sg) for sg in sigs) / 6 for T in allb]
    analyse("su(5) x S3 (copy permutations, group average)", avg, U)
    analyse("su(5), same-copy blocks only", [Bf] + Bcc, U)
    analyse("two-block plane (su(5) x copy rotations)", [Bf, sum(Bcc)], U)
    with open(OUT, "w", encoding="utf-8") as fh:
        fh.write("\n".join(_lines) + "\n")


if __name__ == "__main__":
    sys.exit(main())
