#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Hexagon 論文（hexagon:2612.00191v1）第 13 節の未解決 2 点の調査（2026-12-13、乱数なし）

L. リー乗数公式 μ_R = 3 − C_2(R)/h^∨（命題 7.3）の一般証明の確認
   手で得た証明（記録 md の 4 節）の各段を計算で確かめる。記法は論文 7 節と同じ：
   f は完全反対称な構造定数、(T_a)_bc = −f_abc（= ad e_a）、対称行列 A に対して
       Ω(A) = Σ_p T_p A T_p、 Z_j(A) = Σ_{p,c} f_jpc T_p A T_c、 W_j(A) = Σ_p T(A e_p) T_j T_p、
       (δ_A f) の j スライス = A T_j + T_j A + T(A e_j)。
   段 1（階数 1、A = a a^T、ad_a = Σ a_p T_p）：
       Ω(a a^T) = ad_a²、 W_j = ad_a T_j ad_a、 Z_j = −ad_a T_j ad_a。
   段 2（候補の恒等式 (**)、hexagon_exp4c と同じもの）：
       Ω(A) T_j + T_j Ω(A) + 4 Z_j + 2 W_j = T(Ω(A) e_j)。
       段 1 を入れると [ad_a, [ad_a, ad_j]] = ad([a, [a, e_j]]) で、ヤコビ則そのもの。
   段 3（結論）：全ての対称な A について
       DTri_f(δ_A f) = −(h/2) δ_A f + δ_{Ω(A)} f。
       A がカシミール値 C_2(R) の成分にあれば Ω(A) = (C_2(R)/2 − h) A（補題 7.2）なので、
       DTri_f(δ_A f) = −(h/2) (3 − C_2(R)/h) δ_A f。
   段 4（δ_A f が 0 になる条件）：全ての対称な A について
       ‖δ_A f‖² = 3 (h tr(A²) − 2 tr(A Ω(A)))。
       成分 R の中では ‖δ_A f‖² = 3 h μ_R tr(A²)。よって δ_A f = 0 は μ_R = 0（C_2(R) = 3h）と同じ。
   L-厳密：so(3), so(5), so(6), so(7) を整数の構造定数で（決定論的な整数の a と A）。
   L-倍精度：su(2,3,4), so(5,7,8), sp(2,3)（hexagon_exp4c の作り方）で段 2・段 3 の相対誤差、
       Sym²(g) 上の Ω の固有値から μ = 1 − 2ω/h の一覧（重複度つき）、各固有空間で δ_A f が 0 かどうか。

J. J_3(K)（K = R, C, H, O、3×3 エルミート行列のジョルダン代数、次元 3 + 3 dim K）と Tri
   トレース形式 ⟨X, Y⟩ = Re tr(X∘Y) の正規直交基底 e_a で、構造テンソル c_abc = ⟨e_a∘e_b, e_c⟩ を作る。
   J1. c が完全対称であること、J_3(O) でジョルダン恒等式が成り立つこと（作り方の確認）。
   J2. P = Σ_p U_{e_p}（U_a(b) = 2a∘(a∘b) − a²∘b、ジョルダンの二次表現）の固有値。
       単位元の方向と、トレース 0 の部分で。
   J3. Tri(c)（スライスは掛け算作用素 L_j なので Tri(c)_j = Σ_p L_p L_j L_p）。c が結晶かどうか、
       不変テンソルの基底（u⊗u⊗u、u を 1 本の脚に置いた 3 種、トレース 0 の部分 c0）への分解。
   J4. c0（3 本の脚をトレース 0 の部分に射影したもの）について Tri(c0) = λ c0 の残差と λ、グラムの平坦さ。
"""
import itertools
import json
import sys
import time
from fractions import Fraction
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
OUT_TXT = HERE / "results" / "hexagon_followup_lie_multiplier_proof_and_jordan_check_20261213.txt"
OUT_JSON = HERE / "results" / "hexagon_followup_lie_multiplier_proof_and_jordan_check_20261213.json"

_lines = []
RES = {"L_exact": {}, "L_float": {}, "J": {}}


def log(s=""):
    print(s, flush=True)
    _lines.append(str(s))


def fr(x, maxden=100000):
    return str(Fraction(float(x)).limit_denominator(maxden))


# ---------------------------------------------------------------- L：リー乗数公式

def so_int(n):
    """so(n) の整数の構造定数（基底 L_ab = E_ab − E_ba、f_abc = tr(L_c^T [L_a, L_b]) / 2）。"""
    B = []
    for i, j in itertools.combinations(range(n), 2):
        E = np.zeros((n, n), dtype=np.int64)
        E[i, j], E[j, i] = 1, -1
        B.append(E)
    d = len(B)
    f = np.zeros((d, d, d), dtype=np.int64)
    for a in range(d):
        for b in range(d):
            C = B[a] @ B[b] - B[b] @ B[a]
            for c in range(d):
                t = int(np.sum(B[c] * C))
                assert t % 2 == 0
                f[a, b, c] = t // 2
    return f


def delta_A(A, f):
    return (np.einsum("ia,ajk->ijk", A, f) + np.einsum("ja,iak->ijk", A, f) + np.einsum("ka,ija->ijk", A, f))


def dtri(f, v):
    return (np.einsum("ipq,qjr,rpk->ijk", v, f, f, optimize=True) + np.einsum("ipq,qjr,rpk->ijk", f, v, f, optimize=True)
            + np.einsum("ipq,qjr,rpk->ijk", f, f, v, optimize=True))


def lie_pieces(f, A):
    d = f.shape[0]
    T = -f                                              # T[a] = ad e_a
    Om = np.einsum("pab,bc,pcd->ad", T, A, T, optimize=True)
    Z = np.einsum("jpc,pab,bx,cxy->jay", f, T, A, T, optimize=True)        # Z[j] = Σ f_jpc T_p A T_c
    TA = np.einsum("ap,abc->pbc", A, T)                                     # TA[p] = T(A e_p)
    W = np.einsum("pab,jbc,pcd->jad", TA, T, T, optimize=True)             # W[j] = Σ_p T(A e_p) T_j T_p
    return T, Om, Z, W, TA


def check_exact(name, f):
    d = f.shape[0]
    assert np.array_equal(f, -f.transpose(1, 0, 2)) and np.array_equal(f, f.transpose(1, 2, 0))
    K = np.einsum("abc,dbc->ad", f, f)
    h = int(K[0, 0])
    assert np.array_equal(K, h * np.eye(d, dtype=np.int64))
    jac = (np.einsum("abe,ecd->abcd", f, f) + np.einsum("bce,ead->abcd", f, f) + np.einsum("cae,ebd->abcd", f, f))
    assert not jac.any()
    idx = np.arange(d)
    a = (2 * idx + 1) % 5 - 2
    S = (3 * idx[:, None] + 5 * idx[None, :] + idx[:, None] * idx[None, :]) % 7 - 3
    A = S + S.T
    out = {"dim": d, "h": h}
    # 段 1
    T, Om, Z, W, _ = lie_pieces(f, np.outer(a, a))
    ada = np.einsum("p,pbc->bc", a, T)
    s1a = bool(np.array_equal(Om, ada @ ada))
    sand = np.einsum("ab,jbc,cd->jad", ada, T, ada)
    s1b = bool(np.array_equal(W, sand))
    s1c = bool(np.array_equal(Z, -sand))
    # 段 2
    T, Om, Z, W, TA = lie_pieces(f, A)
    lhs = np.einsum("ab,jbc->jac", Om, T) + np.einsum("jab,bc->jac", T, Om) + 4 * Z + 2 * W
    rhs = np.einsum("aj,abc->jbc", Om, T)
    s2 = bool(np.array_equal(lhs, rhs))
    # 段 3：2 DTri_f(δ_A f) = −h δ_A f + 2 δ_{Ω(A)} f
    dA = delta_A(A, f)
    s3 = bool(np.array_equal(2 * dtri(f, dA), -h * dA + 2 * delta_A(Om, f)))
    s4 = bool(int(np.sum(dA * dA)) == 3 * (h * int(np.trace(A @ A)) - 2 * int(np.trace(A @ Om))))
    tri_ok = bool(np.array_equal(2 * np.einsum("ipq,qjr,rpk->ijk", f, f, f, optimize=True), -h * f))
    out.update({"step1_Omega_eq_ad_a_squared": s1a, "step1_W_eq_ada_Tj_ada": s1b, "step1_Z_eq_minus_ada_Tj_ada": s1c,
                "step2_identity_star_star": s2, "step3_DTri_formula": s3, "step4_norm_formula": s4, "Tri_f_eq_minus_h_over_2_f": tri_ok,
                "delta_A_f_nonzero": bool(dA.any())})
    log(f"  [{name}] 次元 {d}、h = Σf²/d = {h}：Tri(f) = −(h/2) f：{tri_ok}")
    log(f"     段 1：Ω(aaᵀ) = ad_a²：{s1a}、W_j = ad_a T_j ad_a：{s1b}、Z_j = −ad_a T_j ad_a：{s1c}")
    log(f"     段 2：(**)：{s2}　　段 3：DTri_f(δ_A f) = −(h/2) δ_A f + δ_Ω(A) f：{s3}（δ_A f ≠ 0：{bool(dA.any())}）")
    log(f"     段 4：‖δ_A f‖² = 3 (h tr A² − 2 tr(A Ω(A)))：{s4}")
    RES["L_exact"][name] = out


def check_float(name, f):
    d = f.shape[0]
    h = float(np.einsum("abc,abc", f, f) / d)
    a, b = np.meshgrid(np.arange(d), np.arange(d), indexing="ij")
    S = np.sin(1.3 * a + 0.7 * b + 0.1)
    A = S + S.T
    T, Om, Z, W, _ = lie_pieces(f, A)
    lhs = np.einsum("ab,jbc->jac", Om, T) + np.einsum("jab,bc->jac", T, Om) + 4 * Z + 2 * W
    rhs = np.einsum("aj,abc->jbc", Om, T)
    e2 = float(np.max(np.abs(lhs - rhs)) / np.max(np.abs(rhs)))
    dA = delta_A(A, f)
    L = dtri(f, dA)
    R = -0.5 * h * dA + delta_A(Om, f)
    e3 = float(np.max(np.abs(L - R)) / np.max(np.abs(R)))
    # Sym²(g) 上の Ω の固有値
    pairs = [(i, j) for i in range(d) for j in range(i, d)]
    Bs = []
    for i, j in pairs:
        E = np.zeros((d, d))
        if i == j:
            E[i, i] = 1.0
        else:
            E[i, j] = E[j, i] = 1.0 / np.sqrt(2.0)
        Bs.append(E)
    Bs = np.array(Bs)
    OmB = np.einsum("pab,nbc,pcd->nad", T, Bs, T, optimize=True)
    M = np.einsum("mad,nad->mn", Bs, OmB, optimize=True)
    w, V = np.linalg.eigh((M + M.T) / 2)
    comps, i = [], 0
    while i < len(w):
        j = i
        while j < len(w) and abs(w[j] - w[i]) < 1e-7 * max(1.0, h):
            j += 1
        om = float(np.mean(w[i:j]))
        # この固有空間で δ_A f が張る次元
        vecs = np.array([delta_A(np.einsum("n,nab->ab", V[:, k], Bs), f).ravel() for k in range(i, j)])
        sv = np.linalg.svd(vecs, compute_uv=False)
        rank = int(np.sum(sv > 1e-9 * max(1.0, h)))
        mu = 1 - 2 * om / h
        n2 = float(np.sum(vecs[0] ** 2))                     # 固有ベクトルは tr(A²) = 1 に正規化されている
        norm_err = abs(n2 - 3 * h * mu)
        comps.append({"dim": j - i, "omega": om, "C2_over_h": 2 * (om + h) / h, "mu": 1 - 2 * om / h,
                      "mu_fraction": fr(1 - 2 * om / h, 1000), "rank_of_delta_A_f": rank,
                      "delta_A_f_norm2_at_unit_A": n2, "norm_formula_abs_error": norm_err})
        i = j
    log(f"  [{name}] 次元 {d}、h = {h:.6f}：(**) の相対誤差 {e2:.2e}、段 3 の式の相対誤差 {e3:.2e}")
    for c in sorted(comps, key=lambda c: c["C2_over_h"]):
        log(f"       Sym² の成分：次元 {c['dim']:4d}、C_2/h = {c['C2_over_h']:.6f}、μ = 3 − C_2/h = {c['mu']:+.6f}（{c['mu_fraction']}）、"
            f"δ_A f の張る次元 {c['rank_of_delta_A_f']}、‖δ_A f‖² − 3hμ = {c['norm_formula_abs_error']:.1e}")
    RES["L_float"][name] = {"dim": d, "h": h, "identity_star_star_relative_error": e2, "step3_relative_error": e3, "components": comps}


# ---------------------------------------------------------------- J：ジョルダン代数

def jordan_algebra(dK):
    """J_3(K)：正規直交基底の構造テンソル c、単位元の単位ベクトル u、基底の配列（3,3,dK 成分）と積の関数。"""
    from cmp_ops_common_v0 import cd_table
    Tk = cd_table(dK)                                       # e_a e_b = Σ_c Tk[a,b,c] e_c
    conj = np.ones(dK)
    conj[1:] = -1

    def mmul(X, Y):                                         # 3×3 行列の積（成分は K）
        return np.einsum("ija,jkb,abc->ikc", X, Y, Tk, optimize=True)

    def jmul(X, Y):
        return 0.5 * (mmul(X, Y) + mmul(Y, X))

    def tr_re(X):
        return float(X[0, 0, 0] + X[1, 1, 0] + X[2, 2, 0])

    basis = []
    for i in range(3):
        X = np.zeros((3, 3, dK))
        X[i, i, 0] = 1.0
        basis.append(X)
    for i, j in ((0, 1), (0, 2), (1, 2)):
        for a in range(dK):
            X = np.zeros((3, 3, dK))
            X[i, j, a] = 1.0 / np.sqrt(2.0)
            X[j, i, a] = conj[a] / np.sqrt(2.0)
            basis.append(X)
    n = len(basis)
    Bflat = np.array([X.ravel() for X in basis])           # 基底は成分の内積でも直交（トレース形式は成分の内積と一致）
    G = np.array([[tr_re(jmul(x, y)) for y in basis] for x in basis])
    assert np.max(np.abs(G - np.eye(n))) < 1e-12
    c = np.zeros((n, n, n))
    herm_err = 0.0
    for a in range(n):
        for b in range(a, n):
            P = jmul(basis[a], basis[b])
            coef = Bflat @ P.ravel()
            herm_err = max(herm_err, float(np.max(np.abs(P.ravel() - coef @ Bflat))))
            c[a, b] = coef
            c[b, a] = coef
    u = np.zeros(n)
    u[:3] = 1.0 / np.sqrt(3.0)
    return c, u, basis, jmul, herm_err


def check_jordan(name, dK):
    c, u, basis, jmul, herm_err = jordan_algebra(dK)
    n = c.shape[0]
    sym_err = float(max(np.max(np.abs(c - c.transpose(p))) for p in itertools.permutations(range(3))))
    out = {"dim": n, "product_stays_hermitian_max_error": herm_err, "c_total_symmetry_max_error": sym_err}
    log(f"  [{name}] 次元 {n}：積がエルミートに閉じる（誤差 {herm_err:.1e}）、c の完全対称性の誤差 {sym_err:.1e}")
    # ジョルダン恒等式 (x²∘y)∘x = x²∘(y∘x)（決定論的な元で）
    idx = np.arange(n)
    x = np.sin(0.7 * idx + 0.3)
    y = np.cos(1.1 * idx + 0.2)
    mul = lambda p, q: np.einsum("a,b,abc->c", p, q, c)
    x2 = mul(x, x)
    jerr = float(np.max(np.abs(mul(mul(x2, y), x) - mul(x2, mul(y, x)))))
    aerr = float(np.max(np.abs(mul(mul(x, y), x2) - mul(x, mul(y, x2)))))   # 参考：一般には結合的でない
    out["jordan_identity_max_error"] = jerr
    out["non_associativity_sample"] = aerr
    log(f"     ジョルダン恒等式の誤差 {jerr:.1e}（参考：(x∘y)∘x² − x∘(y∘x²) の大きさ {aerr:.3e}）")
    # J2. P = Σ_p U_{e_p} = Σ_p (2 L_p² − L_{e_p∘e_p})
    Lm = c                                                     # L_p = c[p]
    sum_L2 = np.einsum("pab,pbc->ac", Lm, Lm)
    s = np.einsum("ppc->c", c)                                 # Σ_p e_p∘e_p
    P = 2 * sum_L2 - np.einsum("p,pab->ab", s, Lm)
    Pi = np.eye(n) - np.outer(u, u)
    p1 = float(u @ P @ u)
    p0 = float(np.trace(Pi @ P @ Pi) / (n - 1))
    perr = float(np.max(np.abs(P - (p1 * np.outer(u, u) + p0 * Pi))))
    q1 = float(u @ sum_L2 @ u)
    q0 = float(np.trace(Pi @ sum_L2 @ Pi) / (n - 1))
    out.update({"P_on_identity": p1, "P_on_traceless": p0, "P_block_scalar_max_error": perr,
                "sum_Lp2_on_identity": q1, "sum_Lp2_on_traceless": q0})
    log(f"     P = Σ_p U_(e_p)：単位元の方向 {p1:+.10f}（{fr(p1, 1000)}）、トレース 0 の部分 {p0:+.10f}（{fr(p0, 1000)}）、"
        f"この 2 つのスカラーからのずれ {perr:.1e}")
    log(f"     Σ_p L_p²：単位元の方向 {q1:+.10f}（{fr(q1, 1000)}）、トレース 0 の部分 {q0:+.10f}（{fr(q0, 1000)}）")
    # J3. Tri(c)
    tri = lambda T: np.einsum("ipq,qjr,rpk->ijk", T, T, T, optimize=True)
    Tc = tri(c)
    lam = float(np.sum(Tc * c) / np.sum(c * c))
    res = float(np.linalg.norm(Tc - lam * c) / np.linalg.norm(Tc))
    c0 = np.einsum("ia,jb,kc,abc->ijk", Pi, Pi, Pi, c, optimize=True)
    B = {"uuu": np.einsum("i,j,k->ijk", u, u, u),
         "u_on_leg1": np.einsum("i,jk->ijk", u, Pi), "u_on_leg2": np.einsum("j,ik->ijk", u, Pi),
         "u_on_leg3": np.einsum("k,ij->ijk", u, Pi), "c0": c0}

    def coords(X):
        co = {k: float(np.sum(X * v) / np.sum(v * v)) for k, v in B.items()}
        rest = X - sum(co[k] * B[k] for k in B)
        return co, float(np.linalg.norm(rest) / np.linalg.norm(X))
    cc, cr = coords(c)
    tc, tr_ = coords(Tc)
    out.update({"c_norm2": float(np.sum(c * c)), "tri_c_rayleigh": lam, "tri_c_relative_residual": res,
                "c_coordinates": cc, "c_coordinates_residual": cr, "tri_c_coordinates": tc, "tri_c_coordinates_residual": tr_})
    log(f"     c 全体：‖c‖² = {np.sum(c * c):.10f}、Tri(c) と c の比 {lam:+.10f}、比例からのずれ（相対） {res:.3e}"
        f" → 結晶{'である' if res < 1e-9 else 'ではない'}")
    log("       不変テンソルの基底での座標（c → Tri(c)）： " + "、".join(
        f"{k} {cc[k]:+.6f} → {tc[k]:+.6f}" for k in B) + f"（基底の外の残り {cr:.1e} → {tr_:.1e}）")
    # J4. c0
    T0 = tri(c0)
    n0 = float(np.sum(c0 * c0))
    l0 = float(np.sum(T0 * c0) / n0)
    r0 = float(np.linalg.norm(T0 - l0 * c0) / max(np.linalg.norm(T0), 1e-300))
    G0 = np.einsum("acd,bcd->ab", c0, c0)
    g = float(np.trace(G0) / (n - 1))
    gerr = float(np.max(np.abs(G0 - g * Pi)))
    lam_unit = l0 / n0                                         # U = c0/‖c0‖ に対する Tri(U) = lam_unit U
    out.update({"c0_norm2": n0, "tri_c0_ratio": l0, "tri_c0_relative_residual": r0, "c0_lambda_normalised": lam_unit,
                "c0_gram_scalar": g, "c0_gram_flatness_max_error": gerr})
    log(f"     c0（トレース 0 の部分、次元 {n - 1}）：‖c0‖² = {n0:.10f}（{fr(n0, 1000)}）、Tri(c0) = {l0:+.10f}（{fr(l0, 1000)}）c0、"
        f"残差（相対） {r0:.2e}")
    log(f"       正規化した U = c0/‖c0‖ で λ = {lam_unit:+.12f}（{fr(lam_unit, 100000)}）、グラム = {g:.10f}（{fr(g, 1000)}）× 恒等、ずれ {gerr:.1e}")
    RES["J"][name] = out


def main():
    t0 = time.time()
    log("=" * 100)
    log("L. リー乗数公式の証明の各段の確認")
    log("=" * 100)
    log("L-厳密（整数）")
    for n in (3, 5, 6, 7):
        check_exact(f"so({n})", so_int(n))
    log()
    log("L-倍精度（hexagon_exp4c と同じ作り方の 8 つの代数、A = S + Sᵀ、S_ab = sin(1.3a + 0.7b + 0.1)）")
    import hexagon_exp4c_casimir_identity_check_v0 as e4
    for name, f in (("su(2)", e4.su(2)), ("su(3)", e4.su(3)), ("su(4)", e4.su(4)), ("so(5)", e4.so(5)), ("so(7)", e4.so(7)),
                    ("so(8)", e4.so(8)), ("sp(2)", e4.sp(2)), ("sp(3)", e4.sp(3))):
        check_float(name, f)
    log()
    log("=" * 100)
    log("J. J_3(K) の構造テンソルと Tri")
    log("=" * 100)
    for name, dK in (("J_3(R)", 1), ("J_3(C)", 2), ("J_3(H)", 4), ("J_3(O)", 8)):
        check_jordan(name, dK)
    log()
    log(f"Elapsed: {time.time() - t0:.1f} s")
    OUT_TXT.parent.mkdir(parents=True, exist_ok=True)
    OUT_TXT.write_text("\n".join(_lines) + "\n", encoding="utf-8")
    OUT_JSON.write_text(json.dumps(RES, ensure_ascii=False, indent=1) + "\n", encoding="utf-8")
    print(f"Saved -> {OUT_TXT.name}, {OUT_JSON.name}")


if __name__ == "__main__":
    main()
