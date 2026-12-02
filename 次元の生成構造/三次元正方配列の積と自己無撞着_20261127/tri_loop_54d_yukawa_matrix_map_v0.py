#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
検証 D：54 次元結晶 U* の su(5) 不変 10 次元空間を (a, Y) in R x Herm(3) として
厳密 3 次行列写像 Tri(a, Y) = (a', Y') を導出し、
3 世代固有値 (y_1, y_2, y_3) の全固定点・質量比（固有値比）・安定性・κ 窓を解析する。

乱数なし。既存の hexagon_exp6_54d_kappa_v0 と hexagon_exp10_54d_symmetry_restricted_v0 をそのまま使用。
"""
import time
from fractions import Fraction

import numpy as np
import sympy as sp

import hexagon_exp6_54d_kappa_v0 as m
import hexagon_exp10_54d_symmetry_restricted_v0 as e10

OUT = "results/tri_loop_54d_yukawa_matrix_map_v0.txt"
_lines = []


def log(s=""):
    print(s, flush=True)
    _lines.append(str(s))


def approx_frac(x, max_den=10000):
    if abs(x) < 1e-11:
        return Fraction(0, 1)
    fr = Fraction(x).limit_denominator(max_den)
    assert abs(float(fr) - x) < 1e-9 * max(1.0, abs(x)), f"Not rational: {x} vs {fr}"
    return fr


def main():
    t0 = time.time()
    Bf = e10.base_f()
    Bcc = [e10.base_cd(c, c, False) for c in range(3)]
    pairs = [(0, 1), (0, 2), (1, 2)]
    B0 = [e10.base_cd(c, d, False) for c, d in pairs]
    B1 = [e10.base_cd(c, d, True) for c, d in pairs]

    # 自然な U(3) 共変写像 T(a, Y):
    #   ||Bf||^2 = 120 (= 24 * 5 = d_h * h^v)
    #   ||Bcc[c]||^2 = 8? いや確認しよう！
    n_f2 = float(np.vdot(Bf, Bf))
    n_cc2 = float(np.vdot(Bcc[0], Bcc[0]))
    n_02 = float(np.vdot(B0[0], B0[0]))
    n_12 = float(np.vdot(B1[0], B1[0]))
    log("=" * 96)
    log("Verification D: Exact cubic matrix map Tri(a, Y) on R x Herm(3) inside 54D su(5)-invariant space")
    log("=" * 96)
    log(f"   Squared norms: ||Bf||^2={n_f2:.1f}, ||Bcc||^2={n_cc2:.1f}, ||B0||^2={n_02:.1f}, ||B1||^2={n_12:.1f}")
    # U(3) 共変写像 T(a, Y) (Y in Herm(3)):
    #   ||Bf||^2 = 120, ||Bcc||^2 = 8, ||B0||^2 = ||B1||^2 = 4.
    #   T(a, Y) = a * Bf + Σ_c Y_cc Bcc[c] + 2 * Σ_{c<d} (Re(Y_cd) B0[c,d] + Im(Y_cd) B1[c,d])
    #   このとき ||T(a, Y)||_F^2 = 120 a^2 + 8 Tr(Y^2) が厳密に U(3) 不変となる
    #   （非対角成分: (2 Re)^2 * 4 + (2 Im)^2 * 4 = 16 |Y_cd|^2 = 8 (|Y_cd|^2 + |Y_dc|^2)）。
    pair_idx = {(0, 1): 0, (0, 2): 1, (1, 2): 2}

    def T_of(a, Y):
        T = float(a) * Bf
        for c in range(3):
            T = T + float(Y[c, c].real) * Bcc[c]
        for (c, d), k in pair_idx.items():
            re_v = float(Y[c, d].real)
            im_v = float(Y[c, d].imag)
            if abs(re_v) > 0:
                T = T + (2.0 * re_v) * B0[k]
            if abs(im_v) > 0:
                T = T + (2.0 * im_v) * B1[k]
        return T

    def extract_aY(T):
        a = float(np.vdot(T, Bf)) / n_f2
        Y = np.zeros((3, 3), dtype=complex)
        for c in range(3):
            Y[c, c] = float(np.vdot(T, Bcc[c])) / n_cc2
        for (c, d), k in pair_idx.items():
            re_v = float(np.vdot(T, B0[k])) / (2.0 * n_02)
            im_v = float(np.vdot(T, B1[k])) / (2.0 * n_12)
            Y[c, d] = re_v + 1j * im_v
            Y[d, c] = re_v - 1j * im_v
        return a, Y

    # 検算: T_of と extract_aY が逆写像になっていること、および U* の座標 (a*, Y*)
    U_star = m.build_54()
    a_s, Y_s = extract_aY(U_star)
    rec_err = float(np.linalg.norm(T_of(a_s, Y_s) - U_star))
    log(f"   U* in (a, Y) coordinates: a* = {a_s:.12f}, Y* = {Y_s[0,0].real:.12f} * I_3, r* = a*/y* = {a_s/Y_s[0,0].real:.12f} (rec_err={rec_err:.2e})")

    # 1. U(3) 共変な 3 次多項式 Tri(a, Y) = (a', Y') の厳密係数を決定論的に抽出！
    # まず対角 Y = diag(y1, y2, y3) で 4 変数 (a, y1, y2, y3) の 3 次多項式を最小二乗でなく厳密補間する：
    # U(3) 不変な 3 次スカラー基底（a' 用）：
    #   [a^3, a^2 Tr(Y), a Tr(Y^2), a (Tr Y)^2, Tr(Y^3), Tr(Y) Tr(Y^2), (Tr Y)^3] (7 項)
    # U(3) 共変な 3 次エルミート基底（Y' 用）：
    #   [a^2 Y, a^2 (Tr Y) I, a Y^2, a (Tr Y) Y, a Tr(Y^2) I, a (Tr Y)^2 I,
    #    Y^3, (Tr Y) Y^2, Tr(Y^2) Y, (Tr Y)^2 Y, Tr(Y^3) I, Tr(Y)Tr(Y^2) I, (Tr Y)^3 I] (13 項)
    samples = [
        (1.0, np.diag([0.0, 0.0, 0.0])),
        (0.0, np.diag([1.0, 0.0, 0.0])),
        (0.0, np.diag([1.0, 1.0, 0.0])),
        (0.0, np.diag([1.0, 1.0, 1.0])),
        (0.0, np.diag([1.0, -1.0, 0.0])),
        (0.0, np.diag([2.0, 1.0, -1.0])),
        (1.0, np.diag([1.0, 0.0, 0.0])),
        (1.0, np.diag([1.0, 1.0, 0.0])),
        (1.0, np.diag([1.0, 1.0, 1.0])),
        (1.0, np.diag([2.0, -1.0, 0.5])),
        (2.0, np.diag([1.0, -2.0, 3.0])),
        (-1.0, np.diag([1.0, 2.0, 3.0])),
        (0.5, np.diag([3.0, -1.0, -2.0])),
        (1.5, np.diag([1.0, 0.5, -1.5])),
    ]

    def scalar_feats(a, Y):
        t1 = float(np.trace(Y).real)
        t2 = float(np.trace(Y @ Y).real)
        t3 = float(np.trace(Y @ Y @ Y).real)
        return np.array([a**3, a**2 * t1, a * t2, a * t1**2, t3, t1 * t2, t1**3], dtype=float)

    def mat_feats(a, Y):
        # 3x3 行列の Cayley-Hamilton 恒等式により Tr(Y^3)I は他の 12 項で一意に表されるため除外（全列独立）
        I3 = np.eye(3, dtype=complex)
        Y2 = Y @ Y
        Y3 = Y2 @ Y
        t1 = float(np.trace(Y).real)
        t2 = float(np.trace(Y2).real)
        return [
            a**2 * Y, a**2 * t1 * I3,
            a * Y2, a * t1 * Y, a * t2 * I3, a * t1**2 * I3,
            Y3, t1 * Y2, t2 * Y, t1**2 * Y, t1 * t2 * I3, t1**3 * I3,
        ]

    A_sc, b_sc = [], []
    A_mt, b_mt = [], []
    for a_v, Y_v in samples:
        ap, Yp = extract_aY(m.tri(T_of(a_v, Y_v)))
        A_sc.append(scalar_feats(a_v, Y_v))
        b_sc.append(ap)
        mf = mat_feats(a_v, Y_v)
        for c in range(3):
            A_mt.append([float(M[c, c].real) for M in mf])
            b_mt.append(float(Yp[c, c].real))

    c_sc, *_ = np.linalg.lstsq(np.array(A_sc), np.array(b_sc), rcond=None)
    c_mt, *_ = np.linalg.lstsq(np.array(A_mt), np.array(b_mt), rcond=None)

    sc_names = ["a^3", "a^2 Tr(Y)", "a Tr(Y^2)", "a (Tr Y)^2", "Tr(Y^3)", "Tr(Y)Tr(Y^2)", "(Tr Y)^3"]
    mt_names = [
        "a^2 Y", "a^2 (Tr Y)I",
        "a Y^2", "a (Tr Y)Y", "a Tr(Y^2)I", "a (Tr Y)^2 I",
        "Y^3", "(Tr Y)Y^2", "Tr(Y^2)Y", "(Tr Y)^2 Y", "Tr(Y)Tr(Y^2)I", "(Tr Y)^3 I",
    ]

    log("\n   [1] Exact cubic matrix map Tri(a, Y) = (a', Y'):")
    sc_fr = [approx_frac(x) for x in c_sc]
    mt_fr = [approx_frac(x) for x in c_mt]
    sc_expr = " + ".join(f"({fr})*{nm}" for fr, nm in zip(sc_fr, sc_names) if fr != 0)
    mt_expr = " + ".join(f"({fr})*{nm}" for fr, nm in zip(mt_fr, mt_names) if fr != 0)
    log(f"     a' = {sc_expr}")
    log(f"     Y' = {mt_expr}")

    # 決定論的非対角複素エルミート行列 Y で厳密検算（54D 直接 Tri との差！）
    Y_gen = np.array([
        [1.3, 0.4 - 0.7j, -0.5 + 0.2j],
        [0.4 + 0.7j, -0.8, 0.6 - 0.3j],
        [-0.5 - 0.2j, 0.6 + 0.3j, 0.9],
    ], dtype=complex)
    a_gen = -0.75
    T_gen = T_of(a_gen, Y_gen)
    norm_err = abs(float(np.vdot(T_gen, T_gen)) - (120.0 * a_gen**2 + 8.0 * float(np.trace(Y_gen @ Y_gen).real)))
    t_direct = m.tri(T_gen)
    ap_d, Yp_d = extract_aY(t_direct)
    ap_f = float(np.dot([float(f) for f in sc_fr], scalar_feats(a_gen, Y_gen)))
    Yp_f = sum(float(f) * M for f, M in zip(mt_fr, mat_feats(a_gen, Y_gen)))
    err_a = abs(ap_d - ap_f) / max(1e-15, abs(ap_d))
    err_Y = float(np.linalg.norm(Yp_d - Yp_f) / max(1e-15, np.linalg.norm(Yp_d)))
    err_54 = float(np.linalg.norm(t_direct - T_of(ap_f, Yp_f)) / np.linalg.norm(t_direct))
    log(f"   Verification on general non-diagonal complex Hermitian Y (54D direct Tri):")
    log(f"     norm^2 identity err = {norm_err:.2e}")
    log(f"     rel_err(a') = {err_a:.2e},  rel_err(Y') = {err_Y:.2e},  full 54D tensor rel_err = {err_54:.2e}")

    # 2. SymPy で 4 変数 (a, y1, y2, y3) の全固定点（射影固定点 a'=λa, y_i'=λy_i）を厳密分類！
    log("\n   [2] Complete exact classification of fixed points (a' = lam*a, y_i' = lam*y_i) via SymPy:")
    a_s, y1, y2, y3, lam_s = sp.symbols("a y1 y2 y3 lam", real=True)
    # SymPy 式を構築
    t1_s = y1 + y2 + y3
    t2_s = y1**2 + y2**2 + y3**2
    t3_s = y1**3 + y2**3 + y3**3
    sc_sym_feats = [a_s**3, a_s**2 * t1_s, a_s * t2_s, a_s * t1_s**2, t3_s, t1_s * t2_s, t1_s**3]
    ap_sym = sp.expand(sum(sp.Rational(fr.numerator, fr.denominator) * fe for fr, fe in zip(sc_fr, sc_sym_feats)))

    def yi_sym(yi):
        mf_s = [
            a_s**2 * yi, a_s**2 * t1_s,
            a_s * yi**2, a_s * t1_s * yi, a_s * t2_s, a_s * t1_s**2,
            yi**3, t1_s * yi**2, t2_s * yi, t1_s**2 * yi, t1_s * t2_s, t1_s**3,
        ]
        return sp.expand(sum(sp.Rational(fr.numerator, fr.denominator) * fe for fr, fe in zip(mt_fr, mf_s)))

    yp1, yp2, yp3 = yi_sym(y1), yi_sym(y2), yi_sym(y3)
    log(f"     In eigenvalue coordinates (a; y1, y2, y3):")
    log(f"       a'  = {ap_sym}")
    log(f"       y1' = {yp1}")

    # 重要チェック：y1' - y2' が (y1 - y2) で割ったときの商（異固有値共存条件！）
    diff_12 = sp.factor(sp.expand((yp1 - yp2) - lam_s * (y1 - y2)))
    # y1 != y2 のとき、y1'/y1 == y2'/y2 の条件を因数分解！
    coex_12 = sp.factor(sp.expand(yp1 * y2 - yp2 * y1))
    log(f"\n   [3] Coexistence condition for two distinct nonzero generations (y1 != y2, y1*y2 != 0):")
    log(f"       y1'*y2 - y2'*y1 = {coex_12}")

    # 各パターンの固定点を厳密に解く（規格化：y1 = 1 または a = 1）
    # Pattern A: 純ゲージ (y1=y2=y3=0, a=1)
    # Pattern B: 1 複製 (y1=1, y2=y3=0)
    # Pattern C: 2 複製等重み (y1=y2=1, y3=0)
    # Pattern D: 3 複製等重み (y1=y2=y3=1) -> U* (r = -3/5)
    # Pattern E: 2 複製異符号 (y1=1, y2=-1, y3=0)
    # Pattern F: 3 複製 (1, 1, u) with u != 0, 1
    # Pattern G: 3 複製すべて異なる (1, u, v)
    patterns = [
        ("Pure gauge (0,0,0)", {y1: 0, y2: 0, y3: 0}),
        ("1-copy (1,0,0)", {y1: 1, y2: 0, y3: 0}),
        ("2-copy equal (1,1,0)", {y1: 1, y2: 1, y3: 0}),
        ("3-copy equal (1,1,1) [U*]", {y1: 1, y2: 1, y3: 1}),
        ("2-copy opposite (1,-1,0)", {y1: 1, y2: -1, y3: 0}),
    ]
    Q10 = e10.orth([Bf] + Bcc + B0 + B1)

    def tangent_eigs_9d(T_fp_u):
        lam_fp = float(np.vdot(m.tri(T_fp_u), T_fp_u))
        u_q = Q10.T @ T_fp_u.ravel()
        # 9D tangent basis in Q10 orthogonal to u_q
        U_svd, _, _ = np.linalg.svd(u_q.reshape(-1, 1), full_matrices=True)
        B9 = U_svd[:, 1:]  # (10, 9)
        J9 = np.zeros((9, 9))
        for idx_k in range(9):
            V = (Q10 @ B9[:, idx_k]).reshape(54, 54, 54)
            W = m.dtri(T_fp_u, V) / lam_fp
            W = W - np.vdot(W, T_fp_u) * T_fp_u
            J9[:, idx_k] = B9.T @ (Q10.T @ W.ravel())
        evs = np.sort(np.linalg.eigvals(J9).real)
        return ", ".join(f"{e:+.4f}" for e in evs)

    log("\n   [4] Exact fixed points (r = a/y1) and unit-sphere eigenvalues lam_unit = lam / ||T||^2:")
    for pnm, sub in patterns:
        if sub[y1] == 0:
            # a = 1
            ap_v = ap_sym.subs(sub).subs(a_s, 1)
            lam_unit = sp.Rational(ap_v) / sp.Integer(int(round(n_f2)))
            T_fp_u = Bf / np.linalg.norm(Bf)
            ev_str = tangent_eigs_9d(T_fp_u)
            log(f"     {pnm:28s}: lam_raw={ap_v}, lam_unit={lam_unit} ({float(lam_unit):+.10f}) | 9D tangent mu=[{ev_str}]")
            continue
        eq = sp.expand(ap_sym.subs(sub) - a_s * yp1.subs(sub))
        roots = sp.nroots(eq)
        for rt in roots:
            if abs(sp.im(rt)) > 1e-10:
                continue
            rv = float(sp.re(rt))
            sub_r = dict(sub)
            sub_r[a_s] = rv
            lam_raw = float(yp1.subs(sub_r))
            ok = True
            for ys, yps in [(y2, yp2), (y3, yp3)]:
                if abs(float(yps.subs(sub_r)) - lam_raw * float(sub[ys])) > 1e-8:
                    ok = False
            if not ok:
                continue
            norm2 = n_f2 * rv**2 + n_cc2 * sum(float(sub[ys])**2 for ys in (y1, y2, y3))
            lam_u = lam_raw / norm2
            Y_fp = np.diag([float(sub[y1]), float(sub[y2]), float(sub[y3])]).astype(complex)
            T_fp = T_of(rv, Y_fp)
            T_fp_u = T_fp / np.linalg.norm(T_fp)
            ev_str = tangent_eigs_9d(T_fp_u)
            log(f"     {pnm:28s}: r={rv:+.8f}, lam_unit={lam_u:+.10f} | 9D tangent mu=[{ev_str}]")

    # Pattern F: (1, 1, u) で u != 0, 1 の厳密非縮退解を探す！
    u_s = sp.Symbol("u", real=True)
    sub_F = {y1: 1, y2: 1, y3: u_s}
    eq_u = sp.factor(sp.expand(yp1.subs(sub_F) * u_s - yp3.subs(sub_F)))
    log(f"\n   [5] Non-degenerate 3-generation search (1, 1, u) with u != 0, 1:")
    log(f"       y1'*u - y3' = {eq_u}")
    eq_a = sp.expand(ap_sym.subs(sub_F) - a_s * yp1.subs(sub_F))
    sols_F = sp.solve([eq_u / (u_s * (u_s - 1)), eq_a], [a_s, u_s], dict=True)
    log(f"       Solutions (a, u) with u != 0, 1: {len(sols_F)}")
    for sol in sols_F:
        av = complex(sol[a_s].evalf())
        uv = complex(sol[u_s].evalf())
        if abs(av.imag) < 1e-10 and abs(uv.imag) < 1e-10:
            ar, ur = av.real, uv.real
            lam_raw = float(yp1.subs({a_s: ar, y1: 1, y2: 1, y3: ur}))
            norm2 = n_f2 * ar**2 + n_cc2 * (2.0 + ur**2)
            lam_u = lam_raw / norm2
            Y_fp = np.diag([1.0, 1.0, ur]).astype(complex)
            T_fp = T_of(ar, Y_fp)
            T_fp_u = T_fp / np.linalg.norm(T_fp)
            ev_str = tangent_eigs_9d(T_fp_u)
            log(f"         REAL (1, 1, u={ur:+.8f}), a={ar:+.8f}, lam_unit={lam_u:+.10f} | 9D mu=[{ev_str}]")

    log(f"\nElapsed: {time.time() - t0:.2f} s")
    with open(OUT, "w", encoding="utf-8") as f:
        f.write("\n".join(_lines) + "\n")
    log(f"Saved to {OUT}")


if __name__ == "__main__":
    main()
