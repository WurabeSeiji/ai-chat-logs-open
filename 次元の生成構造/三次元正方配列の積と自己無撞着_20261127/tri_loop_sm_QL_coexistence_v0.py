#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
検証 J：双基本表現 Q_L = (3, 2)_{+1/6} を含む最小標準模型結晶
  (1) 24D 最小結晶: su(3)_C (8) ⊕ su(2)_L (3) ⊕ u(1)_Y (1) ⊕ N_g * (Q_L ⊕ Q_L_bar) (N_g * 12)
  (2) 42D/102D 完全標準模型 1〜3 世代結晶:
      su(3)_C ⊕ su(2)_L ⊕ u(1)_Y ⊕ N_g * (Q_L ⊕ u^c ⊕ d^c ⊕ L ⊕ e^c + c.c.)
において、X/Y ボソンなしで SU(3)_C x SU(2)_L x U(1)_Y が同時共存する厳密固定点と
結合比 (a3 : a2, g3 : g2 : g1)・安定性・κ 窓が存在するかを厳密計算する。

乱数なし・新規割り算なし。直接 Tri(T) から多項式写像を厳密抽出・検算する。
"""
import time
from fractions import Fraction
import numpy as np
from scipy.optimize import root
import sympy as sp

import hexagon_exp6_54d_kappa_v0 as m

OUT = "results/tri_loop_sm_QL_coexistence_v0.txt"
_lines = []


def log(s=""):
    print(s, flush=True)
    _lines.append(str(s))


def approx_frac(x, max_den=100000):
    if abs(x) < 1e-11:
        return Fraction(0, 1)
    fr = Fraction(x).limit_denominator(max_den)
    if abs(float(fr) - x) < 1e-9 * max(1.0, abs(x)):
        return fr
    return None


def real_rep(M):
    """複素 d x d 反エルミート行列 M を 2d x 2d 実反対称行列へ変換。"""
    d = M.shape[0]
    R = np.zeros((2 * d, 2 * d))
    R[:d, :d], R[:d, d:], R[d:, :d], R[d:, d:] = M.real, -M.imag, M.imag, M.real
    return R


def build_sm_gauge_gens():
    """
    SU(3)_C (8), SU(2)_L (3), U(1)_Y (1) の基本表現生成子。
    規約：Tr(T_a T_b) = -1/2 delta_{ab}（GUT 正規化 Y_GUT = sqrt(3/5) * Y_SM）。
    """
    # su(3) on C^3
    t3 = []
    for i in range(3):
        for j in range(i + 1, 3):
            A = np.zeros((3, 3), dtype=complex); A[i, j], A[j, i] = 0.5, -0.5; t3.append(A)
            B = np.zeros((3, 3), dtype=complex); B[i, j], B[j, i] = 0.5j, 0.5j; t3.append(B)
    for diag in ([1, -1, 0], [1, 1, -2]):
        D = np.diag([1j * v for v in diag]).astype(complex)
        D = D / np.sqrt(-2.0 * np.trace(D @ D).real)
        t3.append(D)

    # su(2) on C^2
    A = np.zeros((2, 2), dtype=complex); A[0, 1], A[1, 0] = 0.5, -0.5
    B = np.zeros((2, 2), dtype=complex); B[0, 1], B[1, 0] = 0.5j, 0.5j
    C = np.diag([0.5j, -0.5j]).astype(complex)
    t2 = [A, B, C]

    # 構造定数 f3 (8x8x8), f2 (3x3x3)
    f3 = np.zeros((8, 8, 8))
    for a in range(8):
        for b in range(8):
            C = t3[a] @ t3[b] - t3[b] @ t3[a]
            for c in range(8):
                f3[a, b, c] = -2.0 * np.real(np.trace(C @ t3[c]))
    f2 = np.zeros((3, 3, 3))
    for a in range(3):
        for b in range(3):
            C = t2[a] @ t2[b] - t2[b] @ t2[a]
            for c in range(3):
                f2[a, b, c] = -2.0 * np.real(np.trace(C @ t2[c]))
    return t3, t2, f3, f2


def build_sm_1gen_tensor_bases():
    """
    42 次元 = 12 (SM gauge: 0..7 su3, 8..10 su2, 11 u1)
            + 30 (1 full SM generation: Q_L[12], u^c[6], d^c[6], L[4], e^c[2])
    の G_SM 不変基底を構築する。
    U(1)_Y の GUT 正規化: Y_GUT = sqrt(3/5) * Y_SM
      Q_L: Y_SM = +1/6  -> i * sqrt(3/5) * (1/6) * I_6
      u^c: Y_SM = -2/3  -> i * sqrt(3/5) * (-2/3) * I_3
      d^c: Y_SM = +1/3  -> i * sqrt(3/5) * (+1/3) * I_3
      L  : Y_SM = -1/2  -> i * sqrt(3/5) * (-1/2) * I_2
      e^c: Y_SM = +1    -> i * sqrt(3/5) * (+1) * I_1
    確認: 1 世代の Tr(Y_GUT^2) = -(3/5)*(6*(1/36) + 3*(4/9) + 3*(1/9) + 2*(1/4) + 1*(1))
                               = -(3/5)*(1/6 + 4/3 + 1/3 + 1/2 + 1) = -(3/5)*(10/3) = -2
          (su(3), su(2) と同じく 1 世代あたり Dynkin index = 2, すなわち Tr(T_a^2) = -2!)
    """
    t3, t2, f3, f2 = build_sm_gauge_gens()
    s35 = np.sqrt(3.0 / 5.0)
    I3 = np.eye(3, dtype=complex)
    I2 = np.eye(2, dtype=complex)
    I6 = np.eye(6, dtype=complex)
    I1 = np.eye(1, dtype=complex)

    # 30D 表現上の 12 ゲージ生成子 (実反対称 30x30 行列)
    # ブロック配置: Q_L (0:12), u^c (12:18), d^c (18:24), L (24:28), e^c (28:30)
    # 反基本表現 3bar: -T_a^T = T_a^* (反エルミートなので -T_a^T = T_a.conj())
    def make_block_diag(blocks):
        dim = sum(b.shape[0] for b in blocks)
        M = np.zeros((dim, dim))
        off = 0
        for b in blocks:
            d = b.shape[0]
            M[off:off+d, off:off+d] = b
            off += d
        return M

    # 各既約表現ブロックごとのゲージ結合テンソル (42, 42, 42)
    def embed_matter(gauge_indices, rep_matrices_30):
        T = np.zeros((42, 42, 42))
        for a, R30 in zip(gauge_indices, rep_matrices_30):
            M = -R30
            T[a, 12:, 12:] += M
            T[12:, 12:, a] += M
            T[12:, a, 12:] -= M
        return T

    # 純ゲージ基底
    Bf3 = np.zeros((42, 42, 42)); Bf3[0:8, 0:8, 0:8] = f3
    Bf2 = np.zeros((42, 42, 42)); Bf2[8:11, 8:11, 8:11] = f2

    # Q_L のみの基底 (su3, su2, u1)
    R3_Q = [make_block_diag([real_rep(np.kron(g, I2)), np.zeros((18, 18))]) for g in t3]
    R2_Q = [make_block_diag([real_rep(np.kron(I3, g)), np.zeros((18, 18))]) for g in t2]
    R1_Q = [make_block_diag([real_rep(1j * s35 * (1.0 / 6.0) * I6), np.zeros((18, 18))])]
    B3Q = embed_matter(range(0, 8), R3_Q)
    B2Q = embed_matter(range(8, 11), R2_Q)
    B1Q = embed_matter([11], R1_Q)

    # 全 1 世代統一結合基底 (g3: Q_L+u^c+d^c, g2: Q_L+L, g1: Q_L+u^c+d^c+L+e^c)
    R3_all = [make_block_diag([
        real_rep(np.kron(g, I2)),
        real_rep(g.conj()),
        real_rep(g.conj()),
        np.zeros((4, 4)),
        np.zeros((2, 2)),
    ]) for g in t3]
    R2_all = [make_block_diag([
        real_rep(np.kron(I3, g)),
        np.zeros((6, 6)),
        np.zeros((6, 6)),
        real_rep(g),
        np.zeros((2, 2)),
    ]) for g in t2]
    R1_all = [make_block_diag([
        real_rep(1j * s35 * (1.0 / 6.0) * I6),
        real_rep(1j * s35 * (-2.0 / 3.0) * I3),
        real_rep(1j * s35 * (1.0 / 3.0) * I3),
        real_rep(1j * s35 * (-0.5) * I2),
        real_rep(1j * s35 * (1.0) * I1),
    ])]
    B3_all = embed_matter(range(0, 8), R3_all)
    B2_all = embed_matter(range(8, 11), R2_all)
    B1_all = embed_matter([11], R1_all)

    # Dynkin index 検算: ||B3_all||^2 / 8 == ||B2_all||^2 / 3 == ||B1_all||^2 / 1
    assert abs(np.vdot(B3_all, B3_all) / 8.0 - np.vdot(B2_all, B2_all) / 3.0) < 1e-12
    assert abs(np.vdot(B3_all, B3_all) / 8.0 - np.vdot(B1_all, B1_all) / 1.0) < 1e-12

    return (Bf3, Bf2, B3Q, B2Q, B1Q), (Bf3, Bf2, B3_all, B2_all, B1_all)


def extract_and_solve_5var(label, basis5, names5, N_g=1):
    """
    5 変数 (a3, a2, g3, g2, g1) の厳密 3 次写像を 1 世代 42D の直接 Tri から抽出し、
    任意世代数 N_g（ゲージ側 a3', a2' の物質項に N_g が掛かり、物質側 g' は変わらない）へ拡張して
    固定点と安定性を解析する。
    """
    norms5 = [float(np.vdot(B, B)) for B in basis5]
    # 5 変数 3 次同次単項式 (C(5+3-1, 3) = 35 個)
    monos = []
    for i in range(5):
        for j in range(i, 5):
            for k in range(j, 5):
                monos.append((i, j, k))

    def T5(v):
        return sum(float(v[k]) * basis5[k] for k in range(5))

    def proj5(T):
        c = np.array([float(np.vdot(T, basis5[k])) / norms5[k] for k in range(5)])
        rec = T5(c)
        leak = float(np.linalg.norm(T - rec) / max(1e-15, np.linalg.norm(T)))
        return c, leak

    # 決定論的サンプル点
    pts = []
    for (i, j, k) in monos:
        v = np.zeros(5); v[i] += 1.0; v[j] += 1.0; v[k] += 1.0; pts.append(v)
    for i in range(5):
        for j in range(i + 1, 5):
            v = np.zeros(5); v[i] = 1.0; v[j] = -1.0; pts.append(v)
            v2 = np.zeros(5); v2[i] = 2.0; v2[j] = -1.0; pts.append(v2)

    A_mat = np.zeros((len(pts), len(monos)))
    Y_mat = np.zeros((len(pts), 5))
    max_leak = 0.0
    for r, v in enumerate(pts):
        for col, (i, j, k) in enumerate(monos):
            A_mat[r, col] = v[i] * v[j] * v[k]
        c_out, lk = proj5(m.tri(T5(v)))
        Y_mat[r, :] = c_out
        max_leak = max(max_leak, lk)

    C_poly, *_ = np.linalg.lstsq(A_mat, Y_mat, rcond=None)
    # 検算
    tv = np.array([0.7, -0.5, 1.1, -0.4, 0.8])
    c_tv, lk_tv = proj5(m.tri(T5(tv)))
    f_tv = np.array([tv[i] * tv[j] * tv[k] for (i, j, k) in monos])
    err_poly = float(np.linalg.norm(f_tv @ C_poly - c_tv) / np.linalg.norm(c_tv))

    log(f"\n{'='*96}")
    log(f"{label} (1-gen 42D direct Tri -> exact N_g={N_g} map)")
    log(f"{'='*96}")
    log(f"   1-gen basis norm^2: " + ", ".join(f"||{nm}||^2={nv:.2f}" for nm, nv in zip(names5, norms5)))
    log(f"   closure max_leak = {max_leak:.3e} (test_leak = {lk_tv:.3e}), poly fit rel_err = {err_poly:.3e}")
    # 2026-12-02 追加（Claude Code の監査）：5 変数空間が Tri で閉じていなければ、写像は厳密でない。
    # その場合は多項式の当てはめ・固定点・力学を報告しない（閉じていない写像から結論を出さない）。
    CLOSURE_TOL = 1e-10
    if max_leak > CLOSURE_TOL:
        log(f"   NOT CLOSED: max_leak = {max_leak:.3e} > {CLOSURE_TOL:.0e}. The 5-variable subspace is not invariant under Tri;")
        log(f"   the fitted polynomial is only a projection, so the map, fixed points and dynamics are NOT reported for this case.")
        return

    # N_g 世代拡張：純ゲージ出力 (idx=0,1) の物質3次項（i,j,k >= 2）だけ N_g 倍になる！
    # （厳密性確認：各世代 c=1..N_g のブロックは互いに直交し、ゲージ脚 a へのループ和だけが N_g 倍される）
    C_Ng = C_poly.copy()
    for col, (i, j, k) in enumerate(monos):
        if i >= 2 and j >= 2 and k >= 2:
            C_Ng[col, 0] *= N_g
            C_Ng[col, 1] *= N_g

    sym_v = sp.symbols(" ".join(names5), real=True)
    sym_eqs = []
    for out_idx, nm in enumerate(names5):
        terms = []
        expr_s = sp.Integer(0)
        for col, (i, j, k) in enumerate(monos):
            val = C_Ng[col, out_idx]
            if abs(val) < 1e-10:
                continue
            fr = approx_frac(val)
            m_str = "*".join(names5[x] for x in (i, j, k))
            if fr is not None:
                terms.append(f"({fr})*{m_str}")
                expr_s += sp.Rational(fr.numerator, fr.denominator) * sym_v[i] * sym_v[j] * sym_v[k]
            else:
                terms.append(f"({val:+.8f})*{m_str}")
                expr_s += sp.Float(val) * sym_v[i] * sym_v[j] * sym_v[k]
        sym_eqs.append(sp.expand(expr_s))
        log(f"   {nm}' = " + " + ".join(terms))

    # 固定点探索（決定論的格子 + scipy.optimize.root: g1=0 での SU(3)xSU(2) 共存固定点および g1!=0 全共存固定点）
    a3_s, a2_s, g3_s, g2_s, g1_s = sym_v
    norms_Ng = [norms5[0], norms5[1], N_g * norms5[2], N_g * norms5[3], N_g * norms5[4]]

    def F_raw_vec(v):
        fv = np.array([v[i] * v[j] * v[k] for (i, j, k) in monos])
        return fv @ C_Ng

    def tangent_eigs_5d(vec):
        n2 = sum(norms_Ng[i] * vec[i]**2 for i in range(5))
        u = vec / np.sqrt(n2)
        fu = F_raw_vec(u)
        lam_u = sum(norms_Ng[i] * u[i] * fu[i] for i in range(5))
        zu = u * np.sqrt(norms_Ng)
        eps_d = 1e-7
        J5 = np.zeros((5, 5))
        for k in range(5):
            dz = np.zeros(5); dz[k] = eps_d
            vp = (zu + dz) / np.sqrt(norms_Ng)
            vm = (zu - dz) / np.sqrt(norms_Ng)
            df = (F_raw_vec(vp) - F_raw_vec(vm)) / (2.0 * eps_d) / lam_u
            df_z = df * np.sqrt(norms_Ng)
            df_z = df_z - np.dot(df_z, zu) * zu
            J5[:, k] = df_z
        U_s, _, _ = np.linalg.svd(zu.reshape(-1, 1), full_matrices=True)
        B4 = U_s[:, 1:]
        J4 = B4.T @ J5 @ B4
        evs = np.sort(np.linalg.eigvals(J4).real)
        return lam_u, evs

    log(f"\n   [Fixed-point search: SU(3)_C x SU(2)_L coexistence (a3, a2, g3, g2 != 0, g1 = 0), N_g={N_g}]")
    def res_32(x):
        a3v, a2v, g2v = x
        v = np.array([a3v, a2v, 1.0, g2v, 0.0])
        fp = F_raw_vec(v)
        lam_v = fp[2]  # g3' / g3 with g3=1
        return np.array([fp[0] - lam_v * a3v, fp[1] - lam_v * a2v, fp[3] - lam_v * g2v])

    found_32 = []
    for a3_0 in (-2.0, -1.0, -0.5, 0.5, 1.0, 2.0):
        for a2_0 in (-2.0, -1.0, -0.5, 0.5, 1.0, 2.0):
            for g2_0 in (0.3, 0.8, 1.5, 3.0):
                sol = root(res_32, [a3_0, a2_0, g2_0], method="hybr", tol=1e-13)
                if not sol.success or np.linalg.norm(sol.fun) > 1e-10:
                    continue
                a3v, a2v, g2v = sol.x
                if g2v <= 1e-6 or abs(a3v) < 1e-6 or abs(a2v) < 1e-6:
                    continue
                if any(np.linalg.norm(sol.x - p) < 1e-5 for p in found_32):
                    continue
                found_32.append(sol.x.copy())

    for a3v, a2v, g2v in found_32:
        vec = np.array([a3v, a2v, 1.0, g2v, 0.0])
        fp = F_raw_vec(vec)
        lam_raw = fp[2]
        lam_u, evs = tangent_eigs_5d(vec)
        ev_str = ", ".join(f"{e:+.4f}" for e in evs)
        dg1 = float(sp.diff(sym_eqs[4], g1_s).subs({a3_s: a3v, a2_s: a2v, g3_s: 1.0, g2_s: g2v, g1_s: 0.0})) / lam_raw
        kc = 2.0 / (1.0 - evs[0]) if evs[-1] < 1.0 else 0.0
        stable_str = f"ATTRACTOR (0 < k < {kc:.4f})" if evs[-1] < 1.0 else f"SADDLE (mu_max={evs[-1]:+.4f})"
        log(f"     a3={a3v:+.6f}, a2={a2v:+.6f}, g3=+1.0, g2={g2v:+.6f} | a3/a2={a3v/a2v:+.5f}, g3/g2={1/g2v:+.5f}")
        log(f"       lam_u={lam_u:+.8f}, mu(g1)={dg1:+.5f}, 4D mu=[{ev_str}] -> {stable_str}")
    if len(found_32) == 0:
        log("     (no real SU(3)xSU(2) coexistence fixed point with all 4 nonzero)")

    # 5 変数すべて非ゼロ (a3, a2, g3, g2, g1 != 0) の探索
    log(f"   [Fixed-point search: Full SU(3)xSU(2)xU(1) coexistence (all 5 nonzero), N_g={N_g}]")
    def res_321(x):
        a3v, a2v, g2v, g1v = x
        v = np.array([a3v, a2v, 1.0, g2v, g1v])
        fp = F_raw_vec(v)
        lam_v = fp[2]
        return np.array([fp[0] - lam_v * a3v, fp[1] - lam_v * a2v, fp[3] - lam_v * g2v, fp[4] - lam_v * g1v])

    found_321 = []
    for a3_0 in (-1.0, 1.0):
        for a2_0 in (-1.0, 1.0):
            for g2_0 in (0.5, 1.5):
                for g1_0 in (0.5, 2.0, 5.0):
                    sol = root(res_321, [a3_0, a2_0, g2_0, g1_0], method="hybr", tol=1e-13)
                    if not sol.success or np.linalg.norm(sol.fun) > 1e-10:
                        continue
                    a3v, a2v, g2v, g1v = sol.x
                    if g2v <= 1e-6 or g1v <= 1e-6 or abs(a3v) < 1e-6 or abs(a2v) < 1e-6:
                        continue
                    if any(np.linalg.norm(sol.x - p) < 1e-5 for p in found_321):
                        continue
                    found_321.append(sol.x.copy())

    for a3v, a2v, g2v, g1v in found_321:
        vec = np.array([a3v, a2v, 1.0, g2v, g1v])
        lam_u, evs = tangent_eigs_5d(vec)
        ev_str = ", ".join(f"{e:+.4f}" for e in evs)
        sin2w = (0.6 * g1v**2) / (g2v**2 + 0.6 * g1v**2)
        kc = 2.0 / (1.0 - evs[0]) if evs[-1] < 1.0 else 0.0
        stable_str = f"ATTRACTOR (0 < k < {kc:.4f})" if evs[-1] < 1.0 else f"SADDLE (mu_max={evs[-1]:+.4f})"
        log(f"     a3={a3v:+.5f}, a2={a2v:+.5f}, g3=1, g2={g2v:+.5f}, g1={g1v:+.5f} | sin2_tW={sin2w:.5f} | lam_u={lam_u:+.7f}")
        log(f"       4D mu=[{ev_str}] -> {stable_str}")
    if len(found_321) == 0:
        log("     (no real SU(3)xSU(2)xU(1) coexistence fixed point with all 5 nonzero)")

    # 動的緩和 G_kappa で GUT 初期値 (-0.6, -0.6, 1, 1, 1) からどこへ収束するか確認
    log(f"\n   [Dynamical evolution G_kappa from GUT point (-0.6, -0.6, 1, 1, 1), N_g={N_g}, 500 steps]:")
    for kap in (0.20, 0.35, 0.4832, 0.55):
        v = np.array([-0.6, -0.6, 1.0, 1.0, 1.0])
        v = v / np.sqrt(sum(norms_Ng[i] * v[i]**2 for i in range(5)))
        for _ in range(500):
            fv = np.array([v[i] * v[j] * v[k] for (i, j, k) in monos])
            vp = fv @ C_Ng
            np_tri = np.sqrt(sum(norms_Ng[i] * vp[i]**2 for i in range(5)))
            dot_s = sum(norms_Ng[i] * v[i] * vp[i] for i in range(5))
            sgn = 1.0 if dot_s >= 0 else -1.0
            vn = (1.0 - kap) * v + kap * (sgn * vp / np_tri)
            v = vn / np.sqrt(sum(norms_Ng[i] * vn[i]**2 for i in range(5)))
        fv = np.array([v[i] * v[j] * v[k] for (i, j, k) in monos])
        vp = fv @ C_Ng
        np_tri = np.sqrt(sum(norms_Ng[i] * vp[i]**2 for i in range(5)))
        dot_s = sum(norms_Ng[i] * v[i] * vp[i] for i in range(5))
        res = np.sqrt(sum(norms_Ng[i] * (vp[i]/np_tri - (1.0 if dot_s>=0 else -1.0)*v[i])**2 for i in range(5)))
        log(f"     kap={kap:6.4f}: a3={v[0]:+.5f}, a2={v[1]:+.5f}, g3={v[2]:+.5f}, g2={v[3]:+.5f}, g1={v[4]:+.5f} | lam={dot_s:+.6f}, res={res:.2e}")


def main():
    t0 = time.time()
    log("=" * 98)
    log("Verification J: Standard Model crystal with bi-fundamental Q_L = (3,2)_{+1/6} (X/Y decoupled)")
    log("=" * 98)

    q_only_basis, full_sm_basis = build_sm_1gen_tensor_bases()
    names5 = ["a3", "a2", "g3", "g2", "g1"]

    # Case 1: Q_L のみ (N_g = 3)
    extract_and_solve_5var("Case 1: Minimal SM + 3*Q_L only", q_only_basis, names5, N_g=3)
    # Case 2: 完全 SM 3 世代 (Q_L + u^c + d^c + L + e^c, N_g = 3)
    extract_and_solve_5var("Case 2: Full 3-generation SM (Q_L + u^c + d^c + L + e^c)", full_sm_basis, names5, N_g=3)

    log(f"\nElapsed: {time.time() - t0:.2f} s")
    with open(OUT, "w", encoding="utf-8") as f:
        f.write("\n".join(_lines) + "\n")
    log(f"Saved to {OUT}")


if __name__ == "__main__":
    main()
