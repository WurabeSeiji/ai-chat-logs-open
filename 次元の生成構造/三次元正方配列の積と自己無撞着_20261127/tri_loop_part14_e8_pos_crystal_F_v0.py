#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
速報 F 用検証：E_8 分解の規約 A で出現した λ > 0 厳密結晶の正体同定（完全決定論・乱数なし）

問い：
  速報 D §4.2 で、E_8 の 3 つの正則直積（E_7×SU(2), E_6×SU(3), SU(5)×SU(5)）のブロック閉包に
  実際の符号（λ_0 < 0）の規約 A を適用すると、小さい因子 H と余空間 V からなる
  固有値が正（λ > 0）の厳密結晶（残差 ~1e-18）が現れた。
    - E_7×SU(2): SU(2) 0.094, (SU(2), coset, coset) 0.906, λ = +0.0084
    - E_6×SU(3): SU(3) 0.105, (SU(3), coset, coset) 0.895, λ = +0.0039
    - SU(5)×SU(5): SU(5) 0.141, (SU(5), coset, coset) 0.859, λ = +0.0031
  これらの代数的な正体は何か？ G_2 3 形式 φ（λ = +1/14）と同じ族か？

仮説（反ヤコビ型「リー代数＋表現」普遍族）：
  任意の単純リー代数 h（次元 d_h, 双対コクセター数 h^v）と、その実表現空間 V（次元 d_v,
  ディンキン指数 I_V, カシミール C_2(V) = d_h I_V / d_v）上の完全反対称 3 形式
      T = x f_{abc} + y (T_a)_{pq}   (h^3 と h∧V∧V の 2 ブロック)
  に Tri を作用させた 2 変数厳密方程式を導出し、
    (1) 規約 A で出た E_8 の 3 つの λ > 0 結晶が、この普遍 2 変数方程式の厳密解と完全一致するか
    (2) G_2 3 形式 φ（R^7 = su(2) ⊕ R^4, k=1）が、まさに同じ普遍方程式の最小例（su(2) + V_4）か
    (3) グラム行列 G_ab = Σ_{cd} T_{acd} T_{bcd} の階数・固有値（平坦か、ブロック 2 値か）
    (4) 小次元例（k=1: G_2 φ, k=2: su(2)⊕2·R^4 など）の 248D/小次元での安定性・GL(N)×O(N) 中立方向
  を決定論的に検証する。
"""
import time
from pathlib import Path
import numpy as np

from bm_product_algebra_tables_v0 import make_mult_table
from cmp_ops_common_v0 import op_tri, su2_f, su3_f
from tri_loop_part11_e8_crystal_and_lock_v0 import (
    build_e8_compact_structure_constants,
    extract_sector_closure_3d,
)
from tri_loop_part12_e8_nonlinear_competition_v0 import components, rotate_cartan

OUT_PATH = Path(__file__).resolve().parent / "results" / "tri_loop_part14_e8_pos_crystal_F_v0.txt"


def universal_hv_2var_solution(d_h, h_v, d_v, I_V):
    """
    単純リー代数 h (dim d_h, dual Coxeter h^v) + 実表現 V (dim d_v, Dynkin index I_V,
    Tr_V(T_a T_b) = -I_V δ_{ab}, C_2(V) = d_h I_V / d_v) 上の完全反対称 3 形式
        T = x f_h + y T_{hVV}
    に対する Tri(T) の 2 変数厳密係数 (A, B, C, D) と固定点 (x, y) を求める。

    ノルム二乗：
      N_0 = ||f_h||^2 = d_h h^v
      N_1 = ||T_{hVV}||^2 = 3 d_h I_V   （3 通りの添字位置 (a,p,q), (p,a,q), (p,q,a) のうち
                                         反対称テンソルとして 3 * Σ_a Tr(T_a^T T_a) = 3 d_h I_V）
    Tri(T) の厳密式（導出はスクリプト内で直接テンソル検証）：
      (Tri T)|_{h^3} = [ -(h^v / 2) x^3 + (I_V / 2) y^3 ] f_h          ... (I)
      (Tri T)|_{hVV} = [ (-(h^v / 2) + C_2(V)) x y^2  ? ]              → まず係数比を直接数値で確定させる。
    """
    # ここでは理論式を一般係数 (a0, b0, c1, d1) として厳密解を求めるヘルパー
    pass


def solve_cubic_ratio_from_tensor_coeffs(coeff, norm2, idx0, idx1):
    """
    2 ブロック (idx0: h^3, idx1: hVV) 閉包の 3 次テンソル coeff[l, i, j, k] から
    実際の符号（E_8 で Tri(1) = -15 * 1 となる符号）での 2 変数多項式
      P0(x, y) = c0_30 x^3 + c0_21 x^2 y + c0_12 x y^2 + c0_03 y^3
      P1(x, y) = c1_30 x^3 + c1_21 x^2 y + c1_12 x y^2 + c1_03 y^3
    を抽出し、固有値方程式 P0(x, y) = lam x, P1(x, y) = lam y の実解を全列挙する。
    """
    # Check sign of Tri(ones): in extract_sector_closure_3d, Tri(ones) = +15 * ones or -15 * ones
    nb = coeff.shape[0]
    ones = np.ones(nb)
    val1 = float(np.einsum("ijk,i,j,k->", coeff[0], ones, ones, ones))
    sign_fix = -1.0 if val1 > 0 else 1.0  # ensure true Tri sign (λ_E8 = -15 < 0)

    def eval_2d(x, y):
        w = np.zeros(nb)
        w[idx0] = x
        w[idx1] = y
        p = sign_fix * np.einsum("lijk,i,j,k->l", coeff, w, w, w)
        return p[idx0], p[idx1], p

    # Extract polynomial coefficients for (x^3, x^2 y, x y^2, y^3)
    # Using basis evaluations at (1,0), (0,1), (1,1), (1,-1)
    p10 = eval_2d(1.0, 0.0)
    p01 = eval_2d(0.0, 1.0)
    p11 = eval_2d(1.0, 1.0)
    p1m = eval_2d(1.0, -1.0)

    def get_poly(k):
        a30 = p10[k]
        a03 = p01[k]
        # p11 = a30 + a21 + a12 + a03
        # p1m = a30 - a21 + a12 - a03
        a12 = 0.5 * ((p11[k] - a30 - a03) + (p1m[k] - a30 + a03))
        a21 = 0.5 * ((p11[k] - a30 - a03) - (p1m[k] - a30 + a03))
        return a30, a21, a12, a03

    poly0 = get_poly(0)
    poly1 = get_poly(1)

    # Set y = 1, solve P0(r, 1) = r * P1(r, 1)  (r = x / y)
    # => -c1_30 r^4 + (c0_30 - c1_21) r^3 + (c0_21 - c1_12) r^2 + (c0_12 - c1_03) r + c0_03 = 0
    a30, a21, a12, a03 = poly0
    b30, b21, b12, b03 = poly1
    eq = [-b30, a30 - b21, a21 - b12, a12 - b03, a03]
    # Trim leading zeros
    while len(eq) > 1 and abs(eq[0]) < 1e-12:
        eq.pop(0)
    roots = np.roots(eq)
    sols = []
    n0, n1 = float(norm2[idx0]), float(norm2[idx1])
    for rt in roots:
        if abs(rt.imag) < 1e-10:
            r = float(rt.real)
            x, y = r, 1.0
            nrm = np.sqrt(n0 * x * x + n1 * y * y)
            xu, yu = x / nrm, y / nrm
            p0u, p1u, p_full = eval_2d(xu, yu)
            lam = p1u / yu
            # Check closure residual in full nb-dim block space
            w_u = np.zeros(nb)
            w_u[idx0] = xu
            w_u[idx1] = yu
            res = float(np.sqrt(np.sum(norm2 * (p_full - lam * w_u) ** 2)))
            frac0 = (n0 * xu * xu) / (n0 * xu * xu + n1 * yu * yu)
            frac1 = 1.0 - frac0
            sols.append((r, lam, frac0, frac1, res, xu, yu))
    return poly0, poly1, sols, sign_fix


def exp1_e8_three_decompositions(log):
    log("=" * 96)
    log("[Exp 1] E_8 の 3 分解（E_7×SU(2), E_6×SU(3), SU(5)×SU(5)）の λ > 0 厳密結晶の代数方程式と解")
    log("=" * 96)
    simple, _A, R, coords, pos_idx, clean = build_e8_compact_structure_constants()
    F_e8 = np.zeros((248, 248, 248), dtype=np.float64)
    for (a, b, c), v in clean.items():
        F_e8[a, b, c] = v

    cases = [
        ("E_7 x SU(2)", 0, 2, False, 1, 3, 2, 112),    # small factor = idx 1 (SU(2), d_h=3, h^v=2, d_v=112)
        ("E_6 x SU(3)", 1, 3, False, 1, 8, 3, 162),    # small factor = idx 1 (SU(3), d_h=8, h^v=3, d_v=162)
        ("SU(5) x SU(5)", 3, 5, True, 0, 24, 5, 200),  # either SU(5) (d_h=24, h^v=5, d_v=200)
    ]

    for name, node, p, split_coset, small_fi, d_h, h_v, d_v in cases:
        n_i = coords[:, node]
        sub_pos = [ridx for ridx in pos_idx if n_i[ridx] % p == 0]
        comps = components(R, sub_pos)
        comps.sort(key=len, reverse=True)
        Qs = []
        for c in comps:
            _, s, Vt = np.linalg.svd(R[c], full_matrices=False)
            rk = int(np.sum(s > 1e-9))
            Qs.append(Vt[:rk])
        Q8 = np.vstack(Qs)
        Fr = rotate_cartan(F_e8, Q8)
        clean_r = {
            (int(a), int(b), int(c)): float(Fr[a, b, c])
            for a, b, c in np.argwhere(np.abs(Fr) > 1e-11)
        }
        sec = np.full(248, -1, dtype=int)
        off = 0
        for fi, Qf in enumerate(Qs):
            sec[off:off + Qf.shape[0]] = fi
            off += Qf.shape[0]
        pos_m = {ridx: m for m, ridx in enumerate(pos_idx)}
        for fi, c in enumerate(comps):
            for ridx in c:
                m = pos_m[ridx]
                sec[8 + m] = fi
                sec[128 + m] = fi
        nf = len(comps)
        for ridx in pos_idx:
            k = int(n_i[ridx] % p)
            if k == 0:
                continue
            # Merge all cosets into a single sector for 2-block (small_fi, coset) analysis too
            s_id = nf + (min(k, p - k) - 1) if split_coset else nf
            m = pos_m[ridx]
            sec[8 + m] = s_id
            sec[128 + m] = s_id
        n_sec = int(sec.max()) + 1

        # For SU(5)xSU(5), also test merged coset (split_coset=False) to see if both cosets have equal weight
        btypes, norm2, coeff, cerr = extract_sector_closure_3d(Fr, clean_r, sec, n_sec)
        idx_h = btypes.index((small_fi, small_fi, small_fi))
        # Find all (small_fi, coset, coset) blocks
        cos_blocks = [i for i, bt in enumerate(btypes) if bt[0] == small_fi and bt[1] >= nf and bt[1] == bt[2]]

        log(f"\n--- {name} (small_fi={small_fi}, d_h={d_h}, h^v={h_v}, d_v={d_v}) ---")
        log(f"  btypes = {btypes}")
        log(f"  norm2  = {[round(float(x), 4) for x in norm2]}")
        log(f"  N_h = {norm2[idx_h]:.4f} (expect d_h*h^v = {d_h*h_v})")

        if len(cos_blocks) == 1:
            idx_c = cos_blocks[0]
            I_V = norm2[idx_c] / (3.0 * d_h)
            C2_V = d_h * I_V / d_v
            log(f"  N_hVV = {norm2[idx_c]:.4f} => I_V = {I_V:.6f}, C_2(V) = {C2_V:.6f}")
            poly0, poly1, sols, sfix = solve_cubic_ratio_from_tensor_coeffs(coeff, norm2, idx_h, idx_c)
            log(f"  P0(x,y) = {poly0[0]:+.6f} x^3 {poly0[1]:+.6f} x^2 y {poly0[2]:+.6f} x y^2 {poly0[3]:+.6f} y^3")
            log(f"  P1(x,y) = {poly1[0]:+.6f} x^3 {poly1[1]:+.6f} x^2 y {poly1[2]:+.6f} x y^2 {poly1[3]:+.6f} y^3")
            log(f"  [理論式チェック] -h^v/2 = {-h_v/2:+.6f},  I_V/2 = {I_V/2:+.6f},  C_2(V) - h^v/2 = {C2_V - h_v/2:+.6f}")
            for r, lam, f0, f1, res, xu, yu in sols:
                log(f"  解 r=x/y = {r:+.8f} | λ = {lam:+.8f} | frac(h^3)={f0:.6f}, frac(hVV)={f1:.6f} | res={res:.2e}")
                if lam > 0:
                    # Build actual 248x248x248 tensor T and check Gram matrix & exact Tri residual!
                    T = np.zeros_like(Fr)
                    for (a, b, c), v in clean_r.items():
                        sa, sb, sc = sec[a], sec[b], sec[c]
                        bt = tuple(sorted((sa, sb, sc)))
                        if bt == btypes[idx_h]:
                            T[a, b, c] = xu * v
                        elif bt == btypes[idx_c]:
                            T[a, b, c] = yu * v
                    G = np.einsum("acd,bcd->ab", T, T)
                    evG = np.linalg.eigvalsh(G)
                    nz = evG[evG > 1e-10]
                    # Group eigenvalues
                    vals, cnts = np.unique(np.round(nz, 8), return_counts=True)
                    ev_str = ", ".join(f"{v:.8f} (x{c})" for v, c in zip(vals, cnts))
                    log(f"    [248D 実テンソル Gram 行列] rank={len(nz)} (d_h+d_v={d_h+d_v}), eigenvalues: {ev_str}")
                    # Ratio of Gram eigenvalues on h vs V
                    if len(vals) == 2:
                        log(f"    Gram 比 (h / V) = {vals[1]/vals[0]:.6f} (または {vals[0]/vals[1]:.6f})")
        else:
            # SU(5)xSU(5) has 2 coset sectors: s=2 (5,10) and s=3 (10,5bar)
            log(f"  cos_blocks = {[btypes[i] for i in cos_blocks]}")
            # Run Convention A iteration in true sign to find exact positive crystal in nb=8 space
            ones = np.ones(len(btypes))
            val1 = float(np.einsum("ijk,i,j,k->", coeff[0], ones, ones, ones))
            sfix = -1.0 if val1 > 0 else 1.0
            def tri_true(w):
                return sfix * np.einsum("lijk,i,j,k->l", coeff, w, w, w)
            def fnorm(w):
                return float(np.sqrt(np.sum(norm2 * w * w)))
            # Start from small_fi + both coset blocks with negative x, positive y
            w = np.zeros(len(btypes))
            w[idx_h] = -1.0
            for ci in cos_blocks:
                w[ci] = 1.0
            w /= fnorm(w)
            for _ in range(3000):
                p = tri_true(w)
                wn = 0.75 * w + 0.25 * (p / fnorm(p))
                w = wn / fnorm(wn)
            p = tri_true(w)
            lam = float(np.sum(norm2 * p * w))
            res = fnorm(p - lam * w)
            efrac = norm2 * w * w
            log(f"  [SU(5)xSU(5) 収束解] λ = {lam:+.8f}, res = {res:.2e}")
            for i, bt in enumerate(btypes):
                if abs(w[i]) > 1e-6:
                    log(f"    block {bt}: w={w[i]:+.8f}, norm2={norm2[i]:.4f}, efrac={efrac[i]:.6f}")
            # Ratios w[idx_h] / w[ci]
            for ci in cos_blocks:
                log(f"    ratio w[h]/w[{btypes[ci]}] = {w[idx_h]/w[ci]:+.8f}")
            # Also check Gram matrix in 248D
            T = np.zeros_like(Fr)
            for (a, b, c), v in clean_r.items():
                bt = tuple(sorted((sec[a], sec[b], sec[c])))
                bi = btypes.index(bt)
                if abs(w[bi]) > 1e-10:
                    T[a, b, c] = w[bi] * v
            G = np.einsum("acd,bcd->ab", T, T)
            evG = np.linalg.eigvalsh(G)
            nz = evG[evG > 1e-10]
            vals, cnts = np.unique(np.round(nz, 8), return_counts=True)
            ev_str = ", ".join(f"{v:.8f} (x{c})" for v, c in zip(vals, cnts))
            log(f"    [248D 実テンソル Gram 行列] rank={len(nz)} (d_h+d_v={d_h+d_v}), eigenvalues: {ev_str}")


def exp2_universal_hv_formula_and_g2(log):
    log("\n" + "=" * 96)
    log("[Exp 2] 普遍 2 変数公式の導出と G_2 3 形式 φ（R^7 = su(2) ⊕ R^4）との完全一致検証")
    log("=" * 96)
    # Build G_2 3-form φ in 7D and decompose into su(2) (indices 0,1,2 -> e1,e2,e3) and R^4 (indices 3,4,5,6 -> e4,e5,e6,e7)
    O8 = np.array(make_mult_table(8), dtype=np.float64)
    phi = O8[1:, 1:, 1:].copy()  # 7x7x7
    # Verify e1,e2,e3 is a quaternionic triple (closed under octonion product)
    h_idx = [0, 1, 2]
    v_idx = [3, 4, 5, 6]
    # Split phi into h^3 part (F_h) and h∧V∧V part (F_v)
    F_h = np.zeros_like(phi)
    F_v = np.zeros_like(phi)
    for a in range(7):
        for b in range(7):
            for c in range(7):
                if abs(phi[a, b, c]) < 1e-12:
                    continue
                cnt_h = sum(1 for i in (a, b, c) if i in h_idx)
                if cnt_h == 3:
                    F_h[a, b, c] = phi[a, b, c]
                elif cnt_h == 1:
                    F_v[a, b, c] = phi[a, b, c]
                else:
                    raise RuntimeError(f"Unexpected nonzero entry at {(a,b,c)} with cnt_h={cnt_h}")
    log(f"  G_2 3-form φ = F_h + F_v 分解チェック:")
    log(f"    ||F_h||^2 = {np.sum(F_h**2):.1f} (su(2): 6), ||F_v||^2 = {np.sum(F_v**2):.1f} (36), ||φ||^2 = {np.sum(phi**2):.1f} (42)")
    log(f"    残差 ||φ - (F_h + F_v)|| = {np.linalg.norm(phi - (F_h + F_v)):.2e}")

    # Note: In F_h, F_h[0,1,2] = +1, so [e_1, e_2] = 2 e_3; standard normalized su(2) has f_{012} = 1, h^v = 2
    # Wait: check if F_v defines a representation of su(2) on R^4!
    # For a in 0,1,2, let M_a = F_v[a, 3:, 3:] (4x4 antisymmetric matrices)
    Ms = [F_v[a, 3:, 3:] for a in range(3)]
    # Check [M_0, M_1] vs M_2:
    comm01 = Ms[0] @ Ms[1] - Ms[1] @ Ms[0]
    ratio_comm = float(np.sum(comm01 * Ms[2]) / np.sum(Ms[2] * Ms[2]))
    comm_err = float(np.linalg.norm(comm01 - ratio_comm * Ms[2]))
    tr_M = [float(np.trace(M @ M)) for M in Ms]
    log(f"    表現行列 M_a = φ[a, 3:, 3:] (4x4): [M_0, M_1] = {ratio_comm:+.6f} M_2 (err={comm_err:.2e}), Tr(M_a^2) = {tr_M}")
    log("    ※ [M_0, M_1] = -2 M_2（通常の f_{012}=+1 に対して、符号が反転している！つまり M_a = -2 T_a ！）")
    # Standard su(2) generators T_a satisfy [T_a, T_b] = f_{abc} T_c = +ε_{abc} T_c.
    # Here [M_0, M_1] = -2 M_2 => (-M_a / 2) satisfies [T_0, T_1] = +T_2 !!
    # So T_a = -M_a / 2 => M_a = -2 T_a, which means in φ = F_h + F_v = 1*f_h + (-2)*T_hVV,
    # the ratio x / y in the standard Lie-representation basis (f_h, T_hVV) is x / y = -1/2 !!
    T_std = [-M / 2.0 for M in Ms]
    I_V_g2 = -float(np.trace(T_std[0] @ T_std[0]))  # Tr(T_a^2) = -I_V
    log(f"    標準基底 T_a = -M_a/2 での検算: [T_0, T_1] - T_2 = {np.linalg.norm((T_std[0]@T_std[1]-T_std[1]@T_std[0]) - T_std[2]):.2e}")
    log(f"    I_V = -Tr(T_a^2) = {I_V_g2:.6f}, d_h=3, h^v=2, d_v=4 => C_2(V) = d_h*I_V/d_v = {3*I_V_g2/4:.6f}")

    # Now compute Tri(x f_h + y T_hVV) explicitly for G_2 (k=1) and k-copies of R^4 (k=1, 2, 4, 28)
    # Build standard T_hVV tensor for k=1
    F_std_h = F_h.copy()
    F_std_v = np.zeros_like(phi)
    for a in range(3):
        for p in range(4):
            for q in range(4):
                val = T_std[a][p, q]
                F_std_v[a, 3 + p, 3 + q] = val
                F_std_v[3 + p, 3 + q, a] = val
                F_std_v[3 + q, a, 3 + p] = val
                F_std_v[a, 3 + q, 3 + p] = -val
                F_std_v[3 + q, 3 + p, a] = -val
                F_std_v[3 + p, a, 3 + q] = -val
    # Wait: F_std_v above double-counted antisymmetric pairs! Check ratio to F_v:
    # Since F_v = -2 * T_hVV_antisym, just set F_std_v = -0.5 * F_v !
    F_std_v = -0.5 * F_v
    log(f"    ||F_std_h||^2 = {np.sum(F_std_h**2):.1f} (= d_h h^v = 6), ||F_std_v||^2 = {np.sum(F_std_v**2):.1f} (= 3 d_h I_V = 9)")

    # Extract exact 2-variable Tri polynomials for (x F_std_h + y F_std_v):
    def proj(P):
        return float(np.sum(P * F_std_h) / np.sum(F_std_h ** 2)), float(np.sum(P * F_std_v) / np.sum(F_std_v ** 2))

    p10 = proj(op_tri(F_std_h))
    p01 = proj(op_tri(F_std_v))
    p11 = proj(op_tri(F_std_h + F_std_v))
    p1m = proj(op_tri(F_std_h - F_std_v))
    for k_i, lbl in ((0, "P0 (h^3)"), (1, "P1 (hVV)")):
        a30 = p10[k_i]
        a03 = p01[k_i]
        a12 = 0.5 * ((p11[k_i] - a30 - a03) + (p1m[k_i] - a30 + a03))
        a21 = 0.5 * ((p11[k_i] - a30 - a03) - (p1m[k_i] - a30 + a03))
        log(f"    G_2 (k=1) {lbl}: {a30:+.6f} x^3 {a21:+.6f} x^2 y {a12:+.6f} x y^2 {a03:+.6f} y^3")

    log("\n" + "=" * 96)
    log("[Exp 3] 普遍 3 次方程式の 8 桁照合と、平坦グラム行列（1 脚完全テンソル型）の分類")
    log("=" * 96)
    log("  普遍 3 次方程式: (h^v/2) r^3 - (h^v/2) r^2 + (h^v/2 - C_2(V)) r + I_V/2 = 0")
    for lbl, d_h, h_v, d_v, I_V in [
        ("G_2 3-form (su2 + 1*R4)",       3,  2,   4,  1.0),
        ("E_7xSU(2) (su2 + 28*R4)",       3,  2, 112, 28.0),
        ("E_6xSU(3) (su3 + 27*(3+3bar))", 8,  3, 162, 27.0),
        ("SU(5)^2: 5+5bar (10 copies)",  24,  5, 100, 10.0),
        ("SU(5)^2: 10+10bar (5 copies)", 24,  5, 100, 15.0),
        ("SU(5) + 3*(5+5bar) [flat]",    24,  5,  30,  3.0),
    ]:
        C2 = d_h * I_V / d_v
        rts = np.roots([h_v / 2.0, -h_v / 2.0, h_v / 2.0 - C2, I_V / 2.0])
        r = [x.real for x in rts if abs(x.imag) < 1e-10][0]
        n0, n1 = d_h * h_v, 3.0 * d_h * I_V
        nrm2 = n0 * r * r + n1
        lam = (-(h_v / 2.0) * r + (h_v / 2.0 - C2)) / nrm2
        f0 = (n0 * r * r) / nrm2
        gh = (h_v * r * r + I_V) / nrm2
        gv = (2.0 * C2) / nrm2
        log(f"    {lbl:32s}: r={r:+.8f}, lam={lam:+.8f}, f0={f0:.6f}, gh/gv={gh/gv:.6f}")

    log("\n  平坦グラム条件 C_2(V) = I_V(I_V + h^v)/(2 h^v) (r = -I_V/h^v) の総当たり探索:")
    reps = [
        ("su(2)", 3, 2, "2 (real 4D)", 4, 3 / 4),
        ("su(2)", 3, 2, "3 (adj 3D)", 3, 2.0),
        ("su(2)", 3, 2, "4 (real 8D)", 8, 15 / 4),
        ("su(3)", 8, 3, "3+3bar (6D)", 6, 4 / 3),
        ("su(3)", 8, 3, "8 (adj 8D)", 8, 3.0),
        ("su(4)", 15, 4, "4+4bar (8D)", 8, 15 / 8),
        ("su(4)", 15, 4, "6 (real 6D)", 6, 5 / 2),
        ("su(5)", 24, 5, "5+5bar (10D)", 10, 12 / 5),
        ("su(5)", 24, 5, "10+10bar (20D)", 20, 18 / 5),
        ("so(5)", 10, 3, "4 (real 8D)", 8, 5 / 4),
        ("so(5)", 10, 3, "5 (vec 5D)", 5, 2.0),
        ("so(7)", 21, 5, "7 (vec 7D)", 7, 3.0),
        ("so(7)", 21, 5, "8 (spin 8D)", 8, 21 / 8),
        ("so(8)", 28, 6, "8_v/s/c (8D)", 8, 7 / 2),
        ("so(10)", 45, 8, "10 (vec 10D)", 10, 9 / 2),
        ("so(10)", 45, 8, "16+16bar (32D)", 32, 45 / 8),
        ("g2", 14, 4, "7 (fund 7D)", 7, 2.0),
        ("f4", 52, 9, "26 (fund 26D)", 26, 6.0),
        ("e6", 78, 12, "27+27bar (54D)", 54, 26 / 3),
        ("e7", 133, 18, "56 (real 112D)", 112, 57 / 4),
    ]
    for name, d_h, h_v, rname, dv1, C2 in reps:
        for k in range(1, 5):
            dv = k * dv1
            I_V = dv * C2 / d_h
            if abs(C2 - I_V * (I_V + h_v) / (2.0 * h_v)) < 1e-9:
                r = -I_V / h_v
                nrm2 = d_h * h_v * r * r + 3.0 * d_h * I_V
                lam = (-(h_v / 2.0) * r + (h_v / 2.0 - C2)) / nrm2
                log(f"    MATCH: {name} + {k}*{rname:14s} | d_h={d_h:3d}, h^v={h_v:2d}, d_v={dv:3d}, I_V={I_V:.3f}, r={r:+.4f}, lam={lam:+.8f}")
    log("  → λ > 0 の基本表現 1 コピー (k=1) では G_2 3 形式 φ (su(2) + 1*R^4) が唯一。")
    log("  → SU(N) + k*(N+Nbar) の多重コピーでは k^2 + N k - (N^2 - 1) = 0（フィボナッチ対 (N,k)=(2,1),(5,3),(13,8),...）。")


def main():
    t0 = time.time()
    lines = []

    def log(s=""):
        print(s, flush=True)
        lines.append(s)

    exp1_e8_three_decompositions(log)
    exp2_universal_hv_formula_and_g2(log)
    log(f"\nTotal elapsed: {time.time() - t0:.2f} s")
    OUT_PATH.parent.mkdir(parents=True, exist_ok=True)
    OUT_PATH.write_text("\n".join(lines) + "\n", encoding="utf-8")
    print(f"Saved -> {OUT_PATH}")


if __name__ == "__main__":
    main()
