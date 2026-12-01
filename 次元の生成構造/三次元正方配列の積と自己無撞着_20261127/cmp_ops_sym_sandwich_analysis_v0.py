#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Antigravity の候補 2（コミット 878b748f）で見つかった基本型 II（対称サンドイッチ型）
    S(T)_j = Σ_p M_p M_j^T M_p    （M_j = T[:, j, :]、代表 izx,yjx,yzk->ijk）
についての Claude Code の分析。

 [1] 連続対称性：Op(gT) = g Op(T) を満たす g = A⊗1⊗1 + 1⊗B⊗1 + 1⊗1⊗C（A,B,C ∈ gl(N)）の
     リー代数の次元を、決定論的な一般テンソルで解く。S・Tri・メロン型 D を比べる。
 [2] O_8 の安定化部分代数（各演算の対称代数の中で O_8 を動かさないもの）と、その O_8 まわりの
     512 次元の分解（カシミールの固有値）。D4 のルート系から 8v⊗8s⊗8c の既約分解を厳密に出して照合する。
 [3] O_8 まわりの D(F²)（S、Tri、メロン型）の固有値を、[2] の既約成分ごとに読む。
 [4] 完全反対称テンソル（Λ³）で S = −Tri が恒等的に成り立つか。SU(2), SU(3) の全 N³ 空間での
     1 ステップ写像の乗数を S と Tri で比べる。
 [5] O_8 の 1 マス欠陥（速報 B §4.2 と同条件：各マス +1e-4、150 ステップ）を S で全 512 通り。
     行き先を (a) O_8 への射影距離、(b) 周期 1 の結晶か、(c) O(8)^3 不変量が O_8 と同じか、で分類する。
乱数なし。
"""
import collections
import itertools
import sys

import numpy as np

from cmp_ops_common_v0 import cd_table, linearize, op_einsum, op_mel, op_tri, proj_dist, su2_f, su3_f
from cmp_ops_sym2_vogel_all_simple_v0 import RootSystem

OUT = "results/cmp_ops_sym_sandwich_analysis_v0.txt"
_lines = []


def log(s=""):
    print(s, flush=True)
    _lines.append(str(s))


S_SPEC = "izx,yjx,yzk->ijk"
op_S = op_einsum(S_SPEC)


def op_S_sandwich(T):
    N = T.shape[0]
    M = [T[:, j, :] for j in range(N)]
    out = np.zeros_like(T)
    for j in range(N):
        out[:, j, :] = sum(M[p] @ M[j].T @ M[p] for p in range(N))
    return out


def det_tensor(N, a=1.0, b=2.0, c=3.0, d=0.7):
    T = np.zeros((N, N, N))
    for i, j, k in itertools.product(range(N), repeat=3):
        T[i, j, k] = np.sin(a + b * i + c * j + 5 * k + d * i * j) + 0.3 * np.cos(1 + i * k + 2 * j)
    return T


def act(A, B, C, T):
    return (np.einsum("ab,bjk->ajk", A, T) + np.einsum("ab,ibk->iak", B, T)
            + np.einsum("ab,ijb->ija", C, T))


def symmetry_algebra(op, N, tensors):
    n = N * N
    cols = []
    for leg in range(3):
        for a, b in itertools.product(range(N), repeat=2):
            E = np.zeros((N, N))
            E[a, b] = 1.0
            mats = [np.zeros((N, N))] * 3
            mats = [E if l == leg else np.zeros((N, N)) for l in range(3)]
            col = []
            for T in tensors:
                gT = act(*mats, T)
                lhs = linearize(op, T, gT)
                rhs = act(*mats, op(T))
                col.append((lhs - rhs).ravel())
            cols.append(np.concatenate(col))
    Mx = np.array(cols).T
    s = np.linalg.svd(Mx, compute_uv=False)
    tol = 1e-9 * s[0]
    null = int(np.sum(s < tol)) + (Mx.shape[1] - len(s))
    _, _, Vt = np.linalg.svd(Mx)
    basis = Vt[Mx.shape[1] - null:]
    return null, basis, s


def classify_algebra(basis, N):
    """解の基底を (A,B,C) に戻し、反対称部分・対称部分・スカラー部分の次元を数える。"""
    n = N * N
    def parts(v):
        return [v[l * n:(l + 1) * n].reshape(N, N) for l in range(3)]
    sym_dim = np.linalg.matrix_rank(np.array([np.concatenate([(m + m.T).ravel() for m in parts(v)])
                                              for v in basis]), tol=1e-8) if len(basis) else 0
    return sym_dim


def so_basis(N):
    out = []
    for a, b in itertools.combinations(range(N), 2):
        E = np.zeros((N, N))
        E[a, b], E[b, a] = 1.0, -1.0
        out.append(E)
    return out


def stabilizer(gens, T):
    """gens: (A,B,C) の組のリスト。g·T = 0 となる線形結合の基底。"""
    Mx = np.array([act(A, B, C, T).ravel() for A, B, C in gens]).T
    _, s, Vt = np.linalg.svd(Mx)
    r = int(np.sum(s > 1e-9 * s[0]))
    null = Vt[r:]
    out = []
    for v in null:
        A = sum(c * g[0] for c, g in zip(v, gens))
        B = sum(c * g[1] for c, g in zip(v, gens))
        C = sum(c * g[2] for c, g in zip(v, gens))
        out.append((A, B, C))
    return out


def rep_matrix(A, B, C, N):
    I = np.eye(N)
    return np.kron(np.kron(A, I), I) + np.kron(np.kron(I, B), I) + np.kron(np.kron(I, I), C)


def casimir_blocks(stab, N):
    R = [rep_matrix(A, B, C, N) for A, B, C in stab]
    # 生成子の内積（表現行列のトレース形式）で正規直交化してからカシミール
    G = np.array([[np.trace(a.T @ b) for b in R] for a in R])
    w, U = np.linalg.eigh(G)
    keep = [m for m in range(len(R)) if w[m] > 1e-9 * w[-1]]  # 512 上で恒等的に 0 の生成子（自明なスカラー）を除く
    Rn = [sum(U[k, m] * R[k] for k in range(len(R))) / np.sqrt(w[m]) for m in keep]
    Cas = -sum(r @ r for r in Rn)
    Cas = (Cas + Cas.T) / 2
    ev, V = np.linalg.eigh(Cas)
    groups = []
    for val, vec in zip(ev, V.T):
        if groups and abs(groups[-1][0] - val) < 1e-6 * max(1, abs(val)):
            groups[-1][1].append(vec)
        else:
            groups.append([val, [vec]])
    return [(g[0], np.array(g[1]).T) for g in groups], Rn


def jac_F(op, U):
    P = op(U)
    nP = np.linalg.norm(P)
    V = (P / nP).ravel()
    n = U.size
    J = np.zeros((n, n))
    for a in range(n):
        d = np.zeros(n)
        d[a] = 1.0
        J[:, a] = linearize(op, U, d.reshape(U.shape)).ravel() / nP
    return (np.eye(n) - np.outer(V, V)) @ J, P / nP


def jac_F2(op, U):
    J1, U1 = jac_F(op, U)
    J2, U2 = jac_F(op, U1)
    return J2 @ J1


def rat(x, den=(1, 2, 3, 5, 9, 15, 25, 45, 81)):
    for d in den:
        if abs(x * d - round(x * d)) < 1e-7:
            return f"{int(round(x * d))}/{d}" if d > 1 else f"{int(round(x))}"
    return f"{x:.6f}"


def spectrum_str(ev):
    c = collections.Counter()
    for e in ev:
        if abs(e.imag) > 1e-7:
            c[f"{e.real:.4f}{e.imag:+.4f}i"] += 1
        else:
            c[rat(e.real)] += 1
    return ", ".join(f"{k} (×{v})" for k, v in sorted(c.items(), key=lambda kv: -float(eval(kv[0])) if "i" not in kv[0] else 0))


def d4_triple_product():
    """D4 の 8v⊗8s⊗8c の既約分解（Brauer–Klimyk、厳密）。"""
    R = RootSystem("D", 4)
    def orbit(hw):
        seen = {hw}
        fr = [hw]
        while fr:
            nw = []
            for w in fr:
                for i in range(4):
                    s = R.reflect(w, i)
                    if s not in seen:
                        seen.add(s)
                        nw.append(s)
            fr = nw
        return sorted(seen)
    # Bourbaki D4（cartan('D',4)）：α1-α2-α3, α2-α4。8v = ω1, 8s = ω4, 8c = ω3
    v8, s8, c8 = orbit((1, 0, 0, 0)), orbit((0, 0, 0, 1)), orbit((0, 0, 1, 0))
    assert len(v8) == len(s8) == len(c8) == 8
    wts = collections.Counter()
    for a in v8:
        for b in s8:
            for c in c8:
                wts[tuple(x + y + z for x, y, z in zip(a, b, c))] += 1
    dec = R.decompose(dict(wts))
    vec_c2 = R.casimir((1, 0, 0, 0))
    rows = sorted(((R.casimir(l) / vec_c2, l, m, R.weyl_dim(l)) for l, m in dec.items()))
    return rows


def main():
    log("=" * 100)
    log("[1] Continuous symmetry algebra {g = A⊗1⊗1 + 1⊗B⊗1 + 1⊗1⊗C : Op(gT) = g Op(T)}")
    log("=" * 100)
    for N in (3, 4):
        Ts = [det_tensor(N), det_tensor(N, 0.3, 1.1, 2.3, 1.9), det_tensor(N, 2.0, 0.5, 1.7, 0.2)]
        for name, op in (("S (sym. sandwich)", op_S), ("Tri", op_tri), ("Mel (D)", op_mel)):
            null, basis, _ = symmetry_algebra(op, N, Ts)
            symd = classify_algebra(basis, N)
            log(f"   N={N}  {name:18s}: dim = {null:3d}  (trivial scalars a+b+c=0: 2;  so(N)^3 = {3 * N * (N - 1) // 2};"
                f"  gl(N)+so(N) = {N * N + N * (N - 1) // 2});  dim of symmetric parts spanned = {symd}")
    dS = np.max(np.abs(op_S(det_tensor(5)) - op_S_sandwich(det_tensor(5))))
    log(f"   S as Σ_p M_p M_j^T M_p equals einsum {S_SPEC}: max diff {dS:.1e}")

    log("")
    log("=" * 100)
    log("[2] Stabiliser of O_8 and decomposition of the 512-dim tangent space")
    log("=" * 100)
    N = 8
    O8 = cd_table(8)
    U0 = O8 / np.linalg.norm(O8)
    Z = np.zeros((N, N))
    so = so_basis(N)
    gens_S = [(E, Z, Z) for E in so] + [(Z, E, Z) for E in so] + [(Z, Z, E) for E in so]
    stab_S = stabilizer(gens_S, O8)
    log(f"   stabiliser of O_8 in so(8)^3 (symmetry of S and Mel): dim = {len(stab_S)}")
    # Tri の対称性：X⊗Y⊗X^{-T}、無限小で (A, B, −A^T)、A ∈ gl(8), B ∈ so(8)
    gl = []
    for a, b in itertools.product(range(N), repeat=2):
        E = np.zeros((N, N))
        E[a, b] = 1.0
        gl.append(E)
    gens_T = [(E, Z, -E.T) for E in gl] + [(Z, E, Z) for E in so]
    stab_T = stabilizer(gens_T, O8)
    RT = [rep_matrix(A, B, C, N) for A, B, C in stab_T]
    nz = [r for r in RT if np.linalg.norm(r) > 1e-9]
    rk = np.linalg.matrix_rank(np.array([r.ravel() for r in RT]), tol=1e-9)
    asym = max(np.max(np.abs(r + r.T)) for r in RT) if RT else 0
    log(f"   stabiliser of O_8 in gl(8)+so(8) acting as (A, B, −Aᵀ) (symmetry of Tri): dim = {len(stab_T)}, "
        f"effective on the 512 space = {rk} (the scalar (I, 0, −I) acts as 0);  max |R + Rᵀ| = {asym:.1e}")
    rows = d4_triple_product()
    log("   D4 (exact, Brauer–Klimyk): 8v ⊗ 8s ⊗ 8c = " + " ⊕ ".join(
        f"{m}×{d}" if m > 1 else f"{d}" for c, l, m, d in rows))
    for c, l, m, d in rows:
        log(f"      λ = {l}  dim {d:4d}  mult {m}  Casimir / Casimir(8v) = {c}")
    blocks_S, _ = casimir_blocks(stab_S, N)
    # 8v 上のカシミールで規格化（第 1 脚の A 部分だけの表現）
    Rn_vec = None
    A_only = [(A, np.zeros((N, N)), np.zeros((N, N))) for A, B, C in stab_S]
    _, R8 = casimir_blocks(stab_S, N)
    cas8 = None
    # 規格化：512 上の生成子 R と同じ係数で、第 1 脚だけに作用させたときのカシミールを計算
    Rk = [rep_matrix(A, B, C, N) for A, B, C in stab_S]
    Gm = np.array([[np.trace(a.T @ b) for b in Rk] for a in Rk])
    w, U = np.linalg.eigh(Gm)
    A_n = [sum(U[k, m] * stab_S[k][0] for k in range(len(stab_S))) / np.sqrt(w[m]) for m in range(len(stab_S))]
    cas8 = float(np.mean(np.diag(-sum(a @ a for a in A_n))))
    log(f"   so(8) Casimir on the 512 space, in units of its value on 8v:")
    for val, Wb in blocks_S:
        log(f"      Casimir/Casimir(8v) = {val / cas8:8.4f}   dim {Wb.shape[1]}")

    log("")
    log("=" * 100)
    log("[3] D(F²) at O_8, eigenvalues inside each so(8)-Casimir block")
    log("=" * 100)
    for name, op in (("S  izx,yjx,yzk", op_S), ("Mel (D)", op_mel), ("Tri", op_tri)):
        J = jac_F2(op, U0)
        ev = np.linalg.eigvals(J)
        log(f"   {name}: full spectrum of D(F²): {spectrum_str(ev)}")
        comm = max(np.max(np.abs(J @ R - R @ J)) for R in [rep_matrix(A, B, C, N) for A, B, C in stab_S])
        log(f"      max |[D(F²), so(8)_stab]| = {comm:.1e}  (0 means D(F²) commutes with the triality so(8))")
        if comm < 1e-8:
            for val, Wb in blocks_S:
                sub = Wb.T @ J @ Wb
                log(f"      block Casimir/C(8v) = {val / cas8:7.4f}, dim {Wb.shape[1]:3d}: {spectrum_str(np.linalg.eigvals(sub))}")
    # Tri の安定化部分代数に対するカシミール分解
    blocks_T, _ = casimir_blocks(stab_T, N)
    J = jac_F2(op_tri, U0)
    log(f"   Tri: blocks of the Casimir of its own O_8-stabiliser (dim {len(stab_T)}):")
    comm = max(np.max(np.abs(J @ R - R @ J)) for R in [rep_matrix(A, B, C, N) for A, B, C in stab_T])
    log(f"      max |[D(F²)_Tri, stab_Tri]| = {comm:.1e}")
    for val, Wb in blocks_T:
        sub = Wb.T @ J @ Wb
        log(f"      block Casimir = {val:8.4f}, dim {Wb.shape[1]:3d}: {spectrum_str(np.linalg.eigvals(sub))}")
    # O(8)^3 軌道の接空間（S の中立方向のうち対称性で説明できる分）
    orbit = np.array([act(A, Z, Z, U0).ravel() for A in so] + [act(Z, B, Z, U0).ravel() for B in so]
                     + [act(Z, Z, C, U0).ravel() for C in so]).T
    r_orb = np.linalg.matrix_rank(orbit, tol=1e-9)
    log(f"   tangent of the O(8)^3 orbit of O_8: dim {r_orb} (= 84 − {84 - r_orb})")
    JS = jac_F2(op_S, U0)
    res = np.linalg.norm(JS @ orbit - orbit) / np.linalg.norm(orbit)
    log(f"   S: D(F²) acts as identity on the orbit tangent: rel. residual {res:.1e}")
    Qo = np.linalg.svd(orbit)[0][:, :r_orb]
    JT = jac_F2(op_tri, U0)
    w, V = np.linalg.eig(JT)
    for val, nm in ((25 / 9, "25/9"), (1.0, "1"), (1 / 9, "1/9")):
        idx = np.where(np.abs(w - val) < 1e-6)[0]
        Vu, _ = np.linalg.qr(np.real(V[:, idx]))
        sv = np.linalg.svd(Qo.T @ Vu, compute_uv=False)
        log(f"   Tri eigenspace {nm:>4s} (dim {len(idx)}): dimension lying inside the O(8)^3 orbit tangent "
            f"(singular value = 1): {int(np.sum(sv > 1 - 1e-8))}; orthogonal to it (= 0): {int(np.sum(sv < 1e-8))}")

    log("")
    log("=" * 100)
    log("[4] Λ³ (totally antisymmetric) and Lie-algebra crystals")
    log("=" * 100)
    T = det_tensor(6)
    A3 = sum(np.sign(np.linalg.det(np.eye(3)[list(p)])) * T.transpose(p) for p in itertools.permutations(range(3))) / 6
    log(f"   generic Λ³ tensor (N=6): max |S(T) + Tri(T)| = {np.max(np.abs(op_S(A3) + op_tri(A3))):.1e}")
    A13 = (T - T.transpose(2, 1, 0)) / 2
    log(f"   tensor antisymmetric only in legs 1,3 (N=6): max |S + Tri| = {np.max(np.abs(op_S(A13) + op_tri(A13))):.1e}")
    log(f"   generic tensor (N=6): max |S + Tri| = {np.max(np.abs(op_S(T) + op_tri(T))):.2f}  (not an identity in general)")
    for nm, f in (("SU(2)", su2_f()), ("SU(3)", su3_f())):
        U = f / np.linalg.norm(f)
        for opn, op in (("Tri", op_tri), ("S", op_S)):
            J, _ = jac_F(op, U)
            ev = np.linalg.eigvals(J)
            mx = np.max(np.abs(ev))
            # Λ³ 内の乗数
            n = f.shape[0]
            basis = []
            for i, j, k in itertools.combinations(range(n), 3):
                E = np.zeros((n, n, n))
                for p in itertools.permutations(range(3)):
                    idx = tuple((i, j, k)[q] for q in p)
                    E[idx] = np.sign(np.linalg.det(np.eye(3)[list(p)]))
                basis.append(E.ravel() / np.linalg.norm(E))
            Bm = np.array(basis).T
            evL = np.linalg.eigvals(Bm.T @ J @ Bm)
            log(f"   {nm} {opn:3s}: max |multiplier| over full N³ = {mx:.6f};  Λ³ multipliers |μ| = "
                f"{sorted(set(np.round(np.abs(evL), 6)))}")

    log("")
    log("=" * 100)
    log("[5] O_8 single-cell defects (+1e-4 on each of 512 cells, 150 steps; same as Rapid B §4.2)")
    log("=" * 100)
    # 変位を so(8) のカシミール成分に分ける：1（動径）、56（O(8)^3 軌道 = 対称性）、105（35v+35s+35c）、350
    P = {}
    for val, Wb in blocks_S:
        key = {1: "1", 56: "56", 105: "105", 350: "350"}[Wb.shape[1]]
        P[key] = Wb
    def parts(U):
        s = np.sign(np.vdot(U, U0))
        D = (s * U - U0).ravel()
        return {k: float(np.linalg.norm(W.T @ D)) for k, W in P.items()}
    for name, op in (("S", op_S), ("Tri", op_tri)):
        n_close, rows = 0, []
        for pos in np.ndindex(8, 8, 8):
            U = U0.copy()
            U[pos] += 1e-4
            U /= np.linalg.norm(U)
            p0 = parts(U)
            for _ in range(150):
                Pn = op(U)
                U = Pn / np.linalg.norm(Pn)
            d = min(proj_dist(U, U0), proj_dist(U, op(U0)))
            if d < 1e-3:
                n_close += 1
            rows.append((d, p0, parts(U) if d < 1e-3 else None))
        log(f"   {name}: end states within projective distance 1e-3 of O_8: {n_close} / 512;  "
            f"max distance {max(r[0] for r in rows):.2e}")
        if n_close == 512:
            for k in ("56", "350", "105", "1"):
                r = [b[2][k] / b[1][k] for b in rows if b[1][k] > 1e-12]
                log(f"      component {k:>3s}: |after 150 steps| / |initial| over the cells with a nonzero initial part: "
                    f"min {min(r):.3e}, max {max(r):.3e}  ({len(r)} cells)")
    log("")
    log("   long run under S: defect +eps at cell (1,2,4); norm of the 350 and 56 components vs step n")
    for eps in (1e-4, 1e-2):
        U = U0.copy()
        U[1, 2, 4] += eps
        U /= np.linalg.norm(U)
        marks = {0, 10, 100, 1000, 10000, 100000}
        out = []
        for n in range(0, 100001):
            if n in marks:
                pr = parts(U)
                out.append((n, pr["350"], pr["56"], pr["105"]))
            Pn = op_S(U)
            U = Pn / np.linalg.norm(Pn)
        log(f"      eps = {eps:g}")
        for n, a, b, c in out:
            log(f"         n = {n:6d}: |350| = {a:.6e}   |56| = {b:.6e}   |105| = {c:.1e}")
        (n1, a1, _, _), (n2, a2, _, _) = out[-2], out[-1]
        log(f"         local exponent d ln|350| / d ln n between n = {n1} and {n2}: {np.log(a2 / a1) / np.log(n2 / n1):.4f}")
        if eps == 1e-2:
            # 3 次の項 δ' = δ − c δ³ を仮定したときの c（n と |350| から）：δ_n^{-2} ≈ δ_0^{-2} + 2 c n
            cfit = (a2 ** -2 - a1 ** -2) / (2 * (n2 - n1))
            log(f"         if δ' = δ − c δ³ per step: c ≈ (δ_n2^-2 − δ_n1^-2)/(2(n2 − n1)) = {cfit:.4f}")


    with open(OUT, "w", encoding="utf-8") as f:
        f.write("\n".join(_lines) + "\n")


if __name__ == "__main__":
    sys.exit(main())
