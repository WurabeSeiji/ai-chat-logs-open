#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Hexagon 論文 実験 10b：実験 10 の部分空間を対称性から確かめ直す（乱数なし）。

(a) su(5) の 24 個の生成元すべてについて、実験 10 の 10 個の基底テンソルが不変であること。
(b) 複製の群 U(3)（3 つの複製を複素線形に混ぜる。生成元 9 個：各複製の位相 3、実の回転 3、虚の対称な混合 3）について、
    U* と平面 span{B_f, ΣB_cc} が不変であること、および 10 次元の部分空間が U(3) のもとで閉じること。
(c) su(5) 不変な 10 次元部分空間の中の U* の接方向 9 本を
      平面の向き 1 本、B_cc − B_dd（2 本）、B_cd^0（3 本）、B_cd^1（3 本）
    に分け、後ろの 8 本（3×3 のトレースのないエルミート行列＝ U(3) の随伴、すなわち su(3)）の上で
    接方向の乗数の作用素がちょうど 33/16 倍であること（固有空間であること）を確かめる。
(d) S3 で平均した 3 次元部分空間に残る不安定な向きが、複製を一様に混ぜる向き Σ_{c<d} B_cd^0 の向きであること。
(e) 10 次元の su(5) 不変部分空間の中で、複製のいろいろな対称性（リー群 U(3)、SU(3)、SO(3)、全体の位相 U(1)；
    有限群 S3、Z3、Z2×Z2（2 つの複製の符号を同時に反転）、A4 = (Z2×Z2)⋊Z3、Z2^3（各複製の符号反転））について、
    不変な部分空間の次元と、その中の接方向の乗数を求める。どの対称性で 8 本の不安定な向きがすべて除かれるかを調べる。
表現論からの次元の数え上げ（本文 11.5 節）：Λ^3(adj ⊕ W⊗R^3)、W = R^10 = 5 ⊕ 5bar の su(5) 不変は
  Λ^3 adj から 1、adj ⊗ Λ^2(W⊗R^3) = adj ⊗ (Λ^2W ⊗ Sym^2R^3 ⊕ Sym^2W ⊗ Λ^2R^3) から 6 + 3、他は 0 で、計 10。
"""
import sys

import numpy as np

import hexagon_exp6_54d_kappa_v0 as m
import hexagon_exp10_54d_symmetry_restricted_v0 as e10

OUT = "results/hexagon_exp10b_copy_group_u3_v0.txt"
_lines = []


def log(s=""):
    print(s, flush=True)
    _lines.append(str(s))


def act(X, T):
    return (np.einsum("ia,ajk->ijk", X, T) + np.einsum("ja,iak->ijk", X, T) + np.einsum("ka,ija->ijk", X, T))


def copy_generators():
    I10, J = np.eye(10), e10.J10
    gens = []
    for c in range(3):                      # 各複製の位相
        X = np.zeros((54, 54)); X[e10.blk(c), e10.blk(c)] = J; gens.append(("phase", c, c, X))
    for c in range(3):
        for d in range(c + 1, 3):
            X = np.zeros((54, 54)); X[e10.blk(c), e10.blk(d)] = I10; X[e10.blk(d), e10.blk(c)] = -I10
            gens.append(("rot", c, d, X))
            X = np.zeros((54, 54)); X[e10.blk(c), e10.blk(d)] = J; X[e10.blk(d), e10.blk(c)] = J
            gens.append(("imag", c, d, X))
    return gens


def main():
    log("Experiment 10b: su(5) invariance with all 24 generators; copy group U(3); the eight unstable directions (no random numbers)")
    U = m.build_54()
    lam = float(np.vdot(m.tri(U), U))
    Bf = e10.base_f()
    Bcc = [e10.base_cd(c, c, False) for c in range(3)]
    pairs = [(0, 1), (0, 2), (1, 2)]
    B0 = [e10.base_cd(c, d, False) for c, d in pairs]
    B1 = [e10.base_cd(c, d, True) for c, d in pairs]
    basis = [Bf] + Bcc + B0 + B1
    # (a)
    dmax = max(float(np.abs(e10.gen_action(T, a)).max()) for T in basis for a in range(24))
    log(f"(a) su(5) invariance of the 10 basis tensors, all 24 generators: max |X_a . T| = {dmax:.1e}")
    # (b)
    Q = e10.orth(basis)
    gens = copy_generators()
    dU = max(float(np.abs(act(X, U)).max()) for *_, X in gens)
    plane = [Bf, sum(Bcc)]
    dP = max(float(np.abs(act(X, T)).max()) for *_, X in gens for T in plane)
    leak = 0.0
    for *_, X in gens:
        for T in basis:
            Y = act(X, T).ravel()
            if np.linalg.norm(Y) > 0:
                leak = max(leak, float(np.linalg.norm(Y - Q @ (Q.T @ Y)) / np.linalg.norm(Y)))
    log(f"(b) copy group U(3), 9 generators: max |X . U*| = {dU:.1e}; plane span(B_f, sum B_cc): max |X . T| = {dP:.1e}; "
        f"10-dim subspace closed under U(3): leakage {leak:.1e}")
    # (c) 接方向の乗数の作用素（実験 10 と同じ定義）を 8 本の上で
    def L(V):
        V = V - np.vdot(V, U) * U
        W = m.dtri(U, V) / lam
        return W - np.vdot(W, U) * U
    eight = [Bcc[0] - Bcc[1], Bcc[1] - Bcc[2]] + B0 + B1
    Q8 = e10.orth(eight)
    orthU = float(np.abs(Q8.T @ U.ravel()).max())
    M8 = np.zeros((Q8.shape[1], Q8.shape[1]))
    res = 0.0
    for i in range(Q8.shape[1]):
        V = Q8[:, i].reshape(54, 54, 54)
        W = L(V).ravel()
        M8[:, i] = Q8.T @ W
        res = max(res, float(np.linalg.norm(W - (33 / 16) * Q8[:, i])))
    log(f"(c) eight directions (traceless Hermitian 3x3 in copy space = adjoint of U(3), i.e. su(3)): dim {Q8.shape[1]}, "
        f"max |<v, U*>| = {orthU:.1e}")
    log(f"    tangent operator on them: eigenvalues {np.round(np.sort(np.linalg.eigvals(M8).real), 9).tolist()}; "
        f"max |L v - (33/16) v| = {res:.1e}")
    # 平面の向き
    vp = sum(Bcc) / np.linalg.norm(sum(Bcc)) - np.vdot(sum(Bcc), U) / np.linalg.norm(sum(Bcc)) * U
    vp = vp / np.linalg.norm(vp)
    log(f"    in-plane direction: <v, L v> = {float(np.vdot(vp, L(vp))):.9f} (expected -21/8 = -2.625)")
    # (d) S3 で残る向き：複製を一様に混ぜる
    vmix = sum(B0)  # B0 の和（複製の間を一様に混ぜる、実の対称でトレースのない部分）
    vmix = vmix - np.vdot(vmix, U) * U
    vmix = vmix / np.linalg.norm(vmix)
    r = float(np.linalg.norm(L(vmix) - (33 / 16) * vmix))
    log(f"(d) uniform mixing direction sum_{{c<d}} B_cd^0 (S3-invariant, inside the eight): |L v - (33/16) v| = {r:.1e}")
    # (e)
    dim = Q.shape[1]
    def coords_act(X):
        return np.column_stack([Q.T @ act(X, Q[:, i].reshape(54, 54, 54)).ravel() for i in range(dim)])
    def coords_grp(g):
        return np.column_stack([Q.T @ np.einsum("ia,jb,kc,abc->ijk", g, g, g, Q[:, i].reshape(54, 54, 54), optimize=True).ravel()
                                for i in range(dim)])
    Jm = np.zeros((dim, dim))
    for i in range(dim):
        Jm[:, i] = Q.T @ L(Q[:, i].reshape(54, 54, 54)).ravel()
    uq = Q.T @ U.ravel(); uq = uq / np.linalg.norm(uq)
    def report(name, F):
        # F: 列が Q 座標での不変部分空間の正規直交基底
        T = F - np.outer(uq, uq @ F)
        Tq, Rr = np.linalg.qr(T)
        Tq = Tq[:, np.abs(np.diag(Rr)) > 1e-9]
        w = np.sort(np.linalg.eigvals(Tq.T @ Jm @ Tq).real) if Tq.shape[1] else np.array([])
        nu = int(np.sum(np.abs(w) > 1 + 1e-9))
        log(f"    {name:52s} invariant dim {F.shape[1]:2d}; tangent multipliers {np.round(w, 6).tolist()}; |mu|>1: {nu}")
    def lie_fixed(Xs):
        A = np.vstack([coords_act(X) for X in Xs])
        _, sv, Vt = np.linalg.svd(A)
        null = Vt[np.sum(sv > 1e-9):].T
        return null
    def grp_fixed(gs):
        P = sum(coords_grp(g) for g in gs) / len(gs)
        w, V = np.linalg.eigh((P + P.T) / 2)
        return V[:, w > 0.5]
    def perm_mat(sig):
        g = np.eye(54)
        G = np.zeros((54, 54)); G[:24, :24] = np.eye(24)
        for c in range(3):
            G[e10.blk(sig[c]), e10.blk(c)] = np.eye(10)
        return G
    def sign_mat(sgn):
        G = np.eye(54)
        for c in range(3):
            G[e10.blk(c), e10.blk(c)] *= sgn[c]
        return G
    import itertools
    gens_all = [X for *_, X in gens]
    phases = [X for (k, *_ , X) in gens if k == "phase"]
    rots = [X for (k, *_ , X) in gens if k == "rot"]
    imags = [X for (k, *_ , X) in gens if k == "imag"]
    su3 = rots + imags + [phases[0] - phases[1], phases[1] - phases[2]]
    log("(e) copy symmetries inside the 10-dim su(5)-invariant subspace:")
    report("su(5) only", np.eye(dim))
    report("su(5) x U(1) (overall phase of the copies)", lie_fixed([sum(phases)]))
    report("su(5) x U(3)", lie_fixed(gens_all))
    report("su(5) x SU(3)", lie_fixed(su3))
    report("su(5) x SO(3) (real rotations of the copies)", lie_fixed(rots))
    S3 = [perm_mat(s_) for s_ in itertools.permutations(range(3))]
    Z3 = [perm_mat(s_) for s_ in [(0, 1, 2), (1, 2, 0), (2, 0, 1)]]
    K4 = [sign_mat(t) for t in [(1, 1, 1), (-1, -1, 1), (-1, 1, -1), (1, -1, -1)]]
    Z2c = [sign_mat(t) for t in itertools.product((1, -1), repeat=3)]
    A4 = [a @ b for a in K4 for b in Z3]
    report("su(5) x S3 (permutations)", grp_fixed(S3))
    report("su(5) x Z3 (cyclic permutations)", grp_fixed(Z3))
    report("su(5) x Z2xZ2 (sign flips of two copies)", grp_fixed(K4))
    report("su(5) x Z2^3 (sign flip of each copy)", grp_fixed(Z2c))
    report("su(5) x A4 = (Z2xZ2) x| Z3 (order 12)", grp_fixed(A4))
    report("su(5) x S4 = Z2^3 x| S3 / signed permutations (order 48)", grp_fixed([a @ b for a in Z2c for b in S3]))
    with open(OUT, "w", encoding="utf-8") as fh:
        fh.write("\n".join(_lines) + "\n")


if __name__ == "__main__":
    sys.exit(main())
