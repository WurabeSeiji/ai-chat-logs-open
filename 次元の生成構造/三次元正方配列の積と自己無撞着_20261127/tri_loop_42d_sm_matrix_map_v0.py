#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
検証 H：54 次元結晶 U* から重ボソン X/Y（12 個）を落とした
42 次元標準模型部分空間
    V_SM = su(3)_C (8) ⊕ su(2)_L (3) ⊕ u(1)_Y (1) ⊕ 3(d^c_3 ⊕ d^c_bar_3 ⊕ L_2 ⊕ L_bar_2) (30)
における G_SM = SU(3)_C x SU(2)_L x U(1)_Y 不変写像 Tri(T) の厳密多項式導出と固定点・安定性解析。

乱数なし・新規割り算なし。54D の直接 Tri(T) から厳密に抽出・検算する。
"""
import time
from fractions import Fraction
import numpy as np
import sympy as sp

import hexagon_exp6_54d_kappa_v0 as m

OUT = "results/tri_loop_42d_sm_matrix_map_v0.txt"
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


def build_sm_generators():
    """
    su(5) の 24 生成子を G_SM = su(3)_C (8) + su(2)_L (3) + u(1)_Y (1) + X/Y (12) に正規直交分解する。
    規約: Tr(T_a T_b) = -1/2 delta_{ab}（hexagon_exp6_54d_kappa_v0.py の su5_generators と完全一致）。
    """
    su3, su2, u1, xy = [], [], [], []

    # su(3)_C: indices 0, 1, 2
    for i in range(3):
        for j in range(i + 1, 3):
            A = np.zeros((5, 5), dtype=complex)
            A[i, j], A[j, i] = 0.5, -0.5
            su3.append(A)
            B = np.zeros((5, 5), dtype=complex)
            B[i, j], B[j, i] = 0.5j, 0.5j
            su3.append(B)
    for diag in ([1, -1, 0, 0, 0], [1, 1, -2, 0, 0]):
        D = np.diag([1j * v for v in diag]).astype(complex)
        D = D / np.sqrt(-2.0 * np.trace(D @ D).real)
        su3.append(D)

    # su(2)_L: indices 3, 4
    A = np.zeros((5, 5), dtype=complex); A[3, 4], A[4, 3] = 0.5, -0.5
    B = np.zeros((5, 5), dtype=complex); B[3, 4], B[4, 3] = 0.5j, 0.5j
    C = np.diag([0, 0, 0, 0.5j, -0.5j]).astype(complex)
    su2 = [A, B, C]

    # u(1)_Y: diag(2, 2, 2, -3, -3) * i / sqrt(60)
    Y = np.diag([2j, 2j, 2j, -3j, -3j]).astype(complex)
    Y = Y / np.sqrt(-2.0 * np.trace(Y @ Y).real)
    u1 = [Y]

    # X/Y: i in {0,1,2}, j in {3,4}
    for i in range(3):
        for j in range(3, 5):
            A = np.zeros((5, 5), dtype=complex); A[i, j], A[j, i] = 0.5, -0.5
            B = np.zeros((5, 5), dtype=complex); B[i, j], B[j, i] = 0.5j, 0.5j
            xy.extend([A, B])

    gens = su3 + su2 + u1 + xy
    # 正規直交性確認 Tr(g_a g_b) = -1/2 delta_{ab}
    G = np.zeros((24, 24))
    for a in range(24):
        for b in range(24):
            G[a, b] = -2.0 * np.trace(gens[a] @ gens[b]).real
    assert np.max(np.abs(G - np.eye(24))) < 1e-14
    return gens  # 0..7: su3, 8..10: su2, 11: u1, 12..23: XY


def real10(M):
    R = np.zeros((10, 10))
    R[:5, :5], R[:5, 5:], R[5:, :5], R[5:, 5:] = M.real, -M.imag, M.imag, M.real
    return R


def main():
    t0 = time.time()
    log("=" * 98)
    log("Verification H: Exact 42D Standard Model (X/Y decoupled) Tri map inside 54D crystal")
    log("=" * 98)

    gens = build_sm_generators()
    # 42D インデックス: 0..11 (su3[0..7], su2[8..10], u1[11]), 12..41 (3 copies of 10D matter)
    # 構造定数 f_SM (12 x 12 x 12)
    f12 = np.zeros((12, 12, 12))
    for a in range(12):
        for b in range(12):
            C = gens[a] @ gens[b] - gens[b] @ gens[a]
            for c in range(12):
                f12[a, b, c] = -2.0 * np.real(np.trace(C @ gens[c]))

    # 42D 基底テンソルを構築:
    #   Bf3: su(3)_C 構造定数 (0..7)
    #   Bf2: su(2)_L 構造定数 (8..10)
    # 物質表現: 10D のうち {0,1,2, 5,6,7} が d^c (color 3), {3,4, 8,9} が L (weak 2)
    idx_d = [0, 1, 2, 5, 6, 7]
    idx_L = [3, 4, 8, 9]
    R10 = [real10(g) for g in gens[:12]]

    def make_f_base(sl):
        T = np.zeros((42, 42, 42))
        T[sl, sl, sl] = f12[sl, sl, sl]
        return T

    Bf3 = make_f_base(slice(0, 8))
    Bf2 = make_f_base(slice(8, 11))

    # 物質結合基底 (c, d in {0,1,2}, imag in {False, True})
    # gauge_idx: su3 = range(0,8), su2 = range(8,11), u1 = [11]
    # matter_sub: idx_d or idx_L
    def make_mat_base(gauge_idx, matter_sub, c, d, imag=False):
        T = np.zeros((42, 42, 42))
        oc, od = 12 + 10 * c, 12 + 10 * d
        mask = np.zeros((10, 10))
        for i in matter_sub:
            for j in matter_sub:
                mask[i, j] = 1.0
        for a in gauge_idx:
            R = R10[a] * mask
            if not imag:
                # 対称結合 (Re Y_cd)
                M = -R
                if c == d:
                    T[a, oc:oc+10, oc:oc+10] += M
                    T[oc:oc+10, oc:oc+10, a] += M
                    T[oc:oc+10, a, oc:oc+10] -= M
                else:
                    # c, d 対称化（Verification D の 2*Re(Y_cd)*B0 と同じ規約にするため 1/2 ではなく直接両方向）
                    # ここでは直接 B_cd + B_dc を定義（||T||^2 検算する）
                    T[a, oc:oc+10, od:od+10] += M
                    T[a, od:od+10, oc:oc+10] += M
                    T[oc:oc+10, od:od+10, a] += M
                    T[od:od+10, oc:oc+10, a] += M
                    T[oc:oc+10, a, od:od+10] -= M
                    T[od:od+10, a, oc:oc+10] -= M
            else:
                # 反対称結合 (Im Y_cd): J_10 @ R (複素乗算 i に対応)
                J10 = np.zeros((10, 10))
                J10[:5, 5:] = -np.eye(5)
                J10[5:, :5] = np.eye(5)
                M = -(J10 @ R)
                # (a, c, d) と (a, d, c) の反対称和: M^T = +M? 確認: J10 R は対称なので
                # c -> d が +M, d -> c が -M になる（エルミート行列 i (E_cd - E_dc) に対応）
                T[a, oc:oc+10, od:od+10] += M
                T[a, od:od+10, oc:oc+10] -= M
                T[oc:oc+10, od:od+10, a] += M
                T[od:od+10, oc:oc+10, a] -= M
                T[oc:oc+10, a, od:od+10] -= M
                T[od:od+10, a, oc:oc+10] += M
        return T

    # まず 1 世代対角（あるいは等重み 3 世代 I_3、あるいは一般対角 diag(y1,y2,y3)）で
    # 6 種スカラー/行列の閉包と厳密係数を抽出！
    # 変数:
    #   a3 (Bf3), a2 (Bf2),
    #   Y3d (su3-d^c), Y1d (u1-d^c), Y2L (su2-L), Y1L (u1-L)
    B3d_cc = [make_mat_base(range(0, 8), idx_d, c, c, False) for c in range(3)]
    B1d_cc = [make_mat_base([11], idx_d, c, c, False) for c in range(3)]
    B2L_cc = [make_mat_base(range(8, 11), idx_L, c, c, False) for c in range(3)]
    B1L_cc = [make_mat_base([11], idx_L, c, c, False) for c in range(3)]

    log(f"   Basis norm^2: ||Bf3||^2={np.vdot(Bf3,Bf3):.1f}, ||Bf2||^2={np.vdot(Bf2,Bf2):.1f}, "
        f"||B3d||^2={np.vdot(B3d_cc[0],B3d_cc[0]):.1f}, ||B1d||^2={np.vdot(B1d_cc[0],B1d_cc[0]):.1f}, "
        f"||B2L||^2={np.vdot(B2L_cc[0],B2L_cc[0]):.1f}, ||B1L||^2={np.vdot(B1L_cc[0],B1L_cc[0]):.1f}")

    # 1. まず 6 変数（等重み 3 世代：a3, a2, y3d, y1d, y2L, y1L）の閉包確認！
    #    ※ 対角一般 (y_i) でも各世代 i は独立なので、まず 1 世代 (c=0 のみ) と 3 世代等重み (c=0,1,2) の両方を見る！
    B3d_sum = sum(B3d_cc)
    B1d_sum = sum(B1d_cc)
    B2L_sum = sum(B2L_cc)
    B1L_sum = sum(B1L_cc)
    basis6 = [Bf3, Bf2, B3d_sum, B1d_sum, B2L_sum, B1L_sum]
    names6 = ["a3", "a2", "y3d", "y1d", "y2L", "y1L"]
    norms6 = [float(np.vdot(B, B)) for B in basis6]

    def T6(v):
        return sum(float(v[k]) * basis6[k] for k in range(6))

    def proj6(T):
        c = np.array([float(np.vdot(T, basis6[k])) / norms6[k] for k in range(6)])
        rec = T6(c)
        leak = float(np.linalg.norm(T - rec) / max(1e-15, np.linalg.norm(T)))
        return c, leak

    # 決定的サンプルで閉包（leak）をチェック！
    test_v = np.array([0.7, -0.5, 1.1, -0.4, 0.8, 0.6])
    tr_test = m.tri(T6(test_v))
    c_test, leak_test = proj6(tr_test)
    log(f"\n[1] Exact closure check of 6-var SM-invariant subspace (a3, a2, y3d, y1d, y2L, y1L):")
    log(f"    relative leak outside 6D subspace = {leak_test:.3e}")

    # 6 変数 3 次同次単項式（C(6+3-1, 3) = 56 個）を厳密回帰（決定論的格子）
    monos = []
    for i in range(6):
        for j in range(i, 6):
            for k in range(j, 6):
                monos.append((i, j, k))

    # 決定論的サンプル点（60 点以上、乱数なし）
    pts = []
    for idx_m, (i, j, k) in enumerate(monos):
        v = np.zeros(6)
        v[i] += 1.0
        v[j] += 1.0
        v[k] += 1.0
        pts.append(v)
    # 追加の独立点（符号反転など）
    for i in range(6):
        for j in range(i + 1, 6):
            v = np.zeros(6); v[i] = 1.0; v[j] = -1.0; pts.append(v)
            v2 = np.zeros(6); v2[i] = 2.0; v2[j] = -1.0; pts.append(v2)

    A_mat = np.zeros((len(pts), len(monos)))
    Y_mat = np.zeros((len(pts), 6))
    max_leak = 0.0
    for r, v in enumerate(pts):
        for col, (i, j, k) in enumerate(monos):
            A_mat[r, col] = v[i] * v[j] * v[k]
        c_out, lk = proj6(m.tri(T6(v)))
        Y_mat[r, :] = c_out
        max_leak = max(max_leak, lk)

    log(f"    max relative leak over {len(pts)} deterministic points = {max_leak:.3e}")
    C_poly, *_ = np.linalg.lstsq(A_mat, Y_mat, rcond=None)
    # 検算 on test_v
    f_test = np.array([test_v[i] * test_v[j] * test_v[k] for (i, j, k) in monos])
    pred_test = f_test @ C_poly
    err_poly = float(np.linalg.norm(pred_test - c_test) / np.linalg.norm(c_test))
    log(f"    polynomial fit rel_err on independent test point = {err_poly:.3e}")

    log("\n[2] Exact cubic map Tri(a3, a2, y3d, y1d, y2L, y1L) (3 equal generations; N_g=3):")
    sym_v = sp.symbols("a3 a2 y3d y1d y2L y1L", real=True)
    sym_eqs = []
    for out_idx, nm in enumerate(names6):
        terms = []
        expr_s = sp.Integer(0)
        for col, (i, j, k) in enumerate(monos):
            val = C_poly[col, out_idx]
            if abs(val) < 1e-10:
                continue
            fr = approx_frac(val)
            m_str = "*".join(names6[x] for x in (i, j, k))
            if fr is not None:
                terms.append(f"({fr})*{m_str}")
                expr_s += sp.Rational(fr.numerator, fr.denominator) * sym_v[i] * sym_v[j] * sym_v[k]
            else:
                terms.append(f"({val:+.8f})*{m_str}")
                expr_s += sp.Float(val) * sym_v[i] * sym_v[j] * sym_v[k]
        sym_eqs.append(sp.expand(expr_s))
        log(f"    {nm}' = " + " + ".join(terms))

    # 3. 1 世代 (N_g = 1) vs 3 世代 (N_g = 3) での一般世代行列構造の確認
    #    特に：クォークセクター (a3, y3d, y1d) とレプトンセクター (a2, y2L, y1L) がどう結合しているか！
    log("\n[3] Exact fixed points of the 42D SM map (pure Tri, N_g = 3 equal generations):")
    # セクター別固定点を探る：
    # (A) Color-only (a3, y3d) with a2=y1d=y2L=y1L=0
    # (B) Weak-only (a2, y2L) with a3=y3d=y1d=y1L=0
    # (C) Color+Hypercharge (a3, y3d, y1d) with a2=y2L=y1L=0
    # (D) Weak+Hypercharge (a2, y2L, y1L) with a3=y3d=y1d=0
    # (E) Full 6-var SM fixed point (a3, a2, y3d, y1d, y2L, y1L) all nonzero!
    a3_s, a2_s, y3d_s, y1d_s, y2L_s, y1L_s = sym_v

    def analyze_sector(label, sub_zero, free_vars, norm_var):
        # Set norm_var = 1, solve f_i = lam * v_i
        lam = sp.Symbol("lam", real=True)
        eqs = []
        for idx_v, sv in enumerate(sym_v):
            if sv in sub_zero:
                continue
            eqs.append(sp.expand(sym_eqs[idx_v].subs(sub_zero).subs(norm_var, 1) - lam * (1 if sv == norm_var else sv)))
        unknowns = [v for v in free_vars if v != norm_var] + [lam]
        sols = sp.solve(eqs, unknowns, dict=True)
        log(f"   --- {label} ---")
        found = 0
        for sol in sols:
            vals = {}
            is_real = True
            for u in unknowns:
                cv = complex(sol[u].evalf())
                if abs(cv.imag) > 1e-8:
                    is_real = False
                    break
                vals[u] = cv.real
            if not is_real or abs(vals[lam]) < 1e-10:
                continue
            vec = np.zeros(6)
            for idx_v, sv in enumerate(sym_v):
                if sv in sub_zero:
                    vec[idx_v] = 0.0
                elif sv == norm_var:
                    vec[idx_v] = 1.0
                else:
                    vec[idx_v] = vals[sv]
            T_fp = T6(vec)
            T_u = T_fp / np.linalg.norm(T_fp)
            lam_u = float(np.vdot(m.tri(T_u), T_u))
            # 6D 接空間ヤコビアン
            # 6D 正規直交基底
            B_u = [B / np.linalg.norm(B) for B in basis6]
            u_c = np.array([float(np.vdot(T_u, b)) for b in B_u])
            U_s, _, _ = np.linalg.svd(u_c.reshape(-1, 1), full_matrices=True)
            B5 = U_s[:, 1:]
            J5 = np.zeros((5, 5))
            for k in range(5):
                V = sum(B5[j, k] * B_u[j] for j in range(6))
                W = m.dtri(T_u, V) / lam_u
                W = W - np.vdot(W, T_u) * T_u
                w_c = np.array([float(np.vdot(W, b)) for b in B_u])
                J5[:, k] = B5.T @ w_c
            evs = np.sort(np.linalg.eigvals(J5).real)
            mu_min, mu_max = evs[0], evs[-1]
            kc = 2.0 / (1.0 - mu_min) if mu_min < 1.0 else 0.0
            v_str = ", ".join(f"{names6[i]}={vec[i]:+.5f}" for i in range(6) if abs(vec[i]) > 1e-7)
            ev_str = ", ".join(f"{e:+.4f}" for e in evs)
            log(f"     {v_str} | lam_u={lam_u:+.8f} | 5D mu=[{ev_str}] | kc={kc:.5f}")
            found += 1
        if found == 0:
            log("     (no real nontrivial fixed point)")

    analyze_sector("A: Pure QCD+d^c (a3, y3d)", {a2_s: 0, y1d_s: 0, y2L_s: 0, y1L_s: 0}, [a3_s, y3d_s], y3d_s)
    analyze_sector("B: Pure Weak+L  (a2, y2L)", {a3_s: 0, y3d_s: 0, y1d_s: 0, y1L_s: 0}, [a2_s, y2L_s], y2L_s)
    analyze_sector("C: QCD+U(1)+d^c (a3, y3d, y1d)", {a2_s: 0, y2L_s: 0, y1L_s: 0}, [a3_s, y3d_s, y1d_s], y3d_s)
    analyze_sector("D: Weak+U(1)+L  (a2, y2L, y1L)", {a3_s: 0, y3d_s: 0, y1d_s: 0}, [a2_s, y2L_s, y1L_s], y2L_s)

    # 4. 動的緩和 G_kappa で 42D SM 6 変数系がどの固定点（共存固定点があるか？）へ引き込まれるか確認
    log("\n[4] Direct dynamical search for full 6-var SM fixed points (all 6 nonzero) via G_kappa:")
    # 決定論的初期値（SU(5) 制限点: a3=a2=-0.6, y3d=y1d=y2L=y1L=1.0）から各 kappa で 400 ステップ進化！
    v_su5 = np.array([-0.6, -0.6, 1.0, 1.0, 1.0, 1.0])
    for kap in (0.10, 0.25, 0.40, 0.4832, 0.55, 0.6408):
        v = v_su5.copy()
        v = v / np.sqrt(sum(norms6[i] * v[i]**2 for i in range(6)))
        for _ in range(400):
            f_v = np.array([v[i] * v[j] * v[k] for (i, j, k) in monos])
            vp = f_v @ C_poly
            np_tri = np.sqrt(sum(norms6[i] * vp[i]**2 for i in range(6)))
            # 符号を揃えて緩和（Tri(T) と T の内積符号）
            dot_s = sum(norms6[i] * v[i] * vp[i] for i in range(6))
            sgn = 1.0 if dot_s >= 0 else -1.0
            vn = (1.0 - kap) * v + kap * (sgn * vp / np_tri)
            v = vn / np.sqrt(sum(norms6[i] * vn[i]**2 for i in range(6)))
        # 最終状態の比と残差
        f_v = np.array([v[i] * v[j] * v[k] for (i, j, k) in monos])
        vp = f_v @ C_poly
        np_tri = np.sqrt(sum(norms6[i] * vp[i]**2 for i in range(6)))
        dot_s = sum(norms6[i] * v[i] * vp[i] for i in range(6))
        res = np.sqrt(sum(norms6[i] * (vp[i]/np_tri - (1.0 if dot_s>=0 else -1.0)*v[i])**2 for i in range(6)))
        log(f"   kap={kap:6.4f}: a3={v[0]:+.5f}, a2={v[1]:+.5f}, y3d={v[2]:+.5f}, y1d={v[3]:+.5f}, y2L={v[4]:+.5f}, y1L={v[5]:+.5f} | lam={dot_s:+.6f}, res={res:.2e}")

    log(f"\nElapsed: {time.time() - t0:.2f} s")
    with open(OUT, "w", encoding="utf-8") as f:
        f.write("\n".join(_lines) + "\n")
    log(f"Saved to {OUT}")


if __name__ == "__main__":
    main()
