#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
速報 H の独立検算と、図のデータの生成（Claude Code, 2026-12-02）。乱数なし。

Antigravity の検証スクリプト A–N の関数は import しない。次を自前で書く：
  八元数積表（Cayley–Dickson）、Tri(T)_ijk = Σ T_ipq T_qjr T_rpk（einsum）、4×4 行列 M による多殻の写像、
  式 (1) の 2 行写像の反復、固定点の解析（sympy）。
例外：54D の結晶 U* とその su(5) 不変 10 次元の基底は、既公開の構成（hexagon_exp6_54d_kappa_v0,
hexagon_exp10_54d_symmetry_restricted_v0）をデータとして使う（縮約・照合は自前）。

割り算・規格化は、検証 A–N と同じもの（F(T) = Tri(T)/||Tri(T)|| と G_κ の normalize）だけを力学に入れる。
比 y_i/y_1、|c_Q|/|c_R| などは読出しの量で、力学には入れない。

出力
  results/tri_loop_rapidH_independent_audit_v0_<group>.txt   検算のログ（group = blocks / multishell / map54 / fixed / logs）
  results/rapidH_data/*.json, *.csv                  図 1〜6 のデータ（plot_rapidH_figures_v0.py が読む）
"""
import csv
import json
import os
import platform
import re
import sys
import time

import numpy as np
import sympy as sp

OUT = "results/tri_loop_rapidH_independent_audit_v0.txt"
DATA = "results/rapidH_data"
os.makedirs(DATA, exist_ok=True)
_lines = []


def log(s=""):
    print(s, flush=True)
    _lines.append(str(s))


def header(title):
    log("\n" + "=" * 100)
    log(title)
    log("=" * 100)


def save_json(name, obj):
    with open(f"{DATA}/{name}", "w", encoding="utf-8") as f:
        json.dump(obj, f, ensure_ascii=False, indent=1)


def save_csv(name, head, rows):
    with open(f"{DATA}/{name}", "w", encoding="utf-8", newline="") as f:
        w = csv.writer(f)
        w.writerow(head)
        for r in rows:
            w.writerow([repr(float(v)) if isinstance(v, (float, np.floating)) else v for v in r])


# =========================================================================== 八元数と Tri（自前）
def conj(x):
    return [x[0]] + [-v for v in x[1:]]


def cd(x, y):
    """Cayley–Dickson 積 (a,b)(c,d) = (ac − d* b, d a + b c*)。"""
    n = len(x)
    if n == 1:
        return [x[0] * y[0]]
    h = n // 2
    a, b, c, d = x[:h], x[h:], y[:h], y[h:]
    left = [p - q for p, q in zip(cd(a, c), cd(conj(d), b))]
    right = [p + q for p, q in zip(cd(d, a), cd(b, conj(c)))]
    return left + right


def oct_table():
    T = np.zeros((8, 8, 8))
    for i in range(8):
        for j in range(8):
            ei = [0] * 8; ei[i] = 1
            ej = [0] * 8; ej[j] = 1
            T[i, j, :] = cd(ei, ej)
    return T


def tri3(A, B, C):
    return np.einsum("ipq,qjr,rpk->ijk", A, B, C, optimize=True)


def tri(T):
    return tri3(T, T, T)


def kron3(A, B):
    n, m = A.shape[0], B.shape[0]
    return np.einsum("ijk,abc->iajbkc", A, B).reshape(n * m, n * m, n * m)


U4 = np.array([1, np.sqrt(3), 1, np.sqrt(3)]) / np.sqrt(8)   # 1 層 O8 の 4 ブロック係数（単位ノルム）
NAMES4 = ["t", "xyz", "R", "Q"]


def part1_blocks():
    header("[1] O8 の (t, xyz, R, Q) 4 ブロック：自前の八元数表と Tri で構造テンソル C_abcd と M を計算")
    O = oct_table()
    assert np.allclose(O[0], np.eye(8)) and all(O[i, i, 0] == -1 for i in range(1, 8))
    E = []
    for g in ([0], [1, 2, 3], [4], [5, 6, 7]):
        P = np.zeros_like(O)
        P[:, g, :] = O[:, g, :]                  # 中央の添字 j で切る（検証 L・N と同じ切り方）
        E.append(P / np.linalg.norm(P))
    C = np.zeros((4, 4, 4, 4))
    leak = 0.0
    for a in range(4):
        for b in range(4):
            for c in range(4):
                S = tri3(E[a], E[b], E[c])
                co = np.array([np.sum(S * E[d]) for d in range(4)])
                C[a, b, c] = co
                if np.linalg.norm(S) > 1e-14:
                    rec = sum(co[d] * E[d] for d in range(4))
                    leak = max(leak, np.linalg.norm(S - rec) / np.linalg.norm(S))
    M = np.array([[C[a, b, a, b] for b in range(4)] for a in range(4)])
    Cdiag = np.zeros_like(C)
    for a in range(4):
        for b in range(4):
            Cdiag[a, b, a, b] = M[a, b]
    log(f"    64 個のサンドイッチの閉包の漏れ max = {leak:.3e}")
    log(f"    max|C − δ_ac δ_bd M_ab| = {np.max(np.abs(C - Cdiag)):.3e}")
    log(f"    24 M =\n{np.round(24 * M, 12)}")
    M_exact = np.array([[3, 3, 3, 3], [-3, 1, 3, 3], [-3, 3, -3, 3], [-3, 3, 3, 1]]) / 24.0
    log(f"    本文の式 (12) との差 max = {np.max(np.abs(M - M_exact)):.3e}")
    # K=2 の 64 次元密テンソルで公式 Tri(x) = x ⊙ (M^T)^{⊗2}(x⊙x) を直接照合（係数は √素数で解析的に置く）
    pr = [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53]
    x = np.sqrt(np.array(pr, float)).reshape(4, 4); x /= np.linalg.norm(x)
    T2 = sum(x[a, b] * kron3(E[a], E[b]) for a in range(4) for b in range(4))
    TT = tri(T2)
    pred = x * np.einsum("ca,db,cd->ab", M, M, x * x)
    got = np.array([[np.sum(TT * kron3(E[a], E[b])) for b in range(4)] for a in range(4)])
    rec = sum(got[a, b] * kron3(E[a], E[b]) for a in range(4) for b in range(4))
    log(f"    K=2（64^3 密テンソル）：公式との差 = {np.max(np.abs(got - pred)):.3e}, "
        f"16 ブロック外への漏れ = {np.linalg.norm(TT - rec) / np.linalg.norm(TT):.3e}")
    tu = U4 * (M.T @ (U4 * U4))
    log(f"    ||Tri(û_O8)|| = {np.linalg.norm(tu):.15f}（3/32 = {3/32:.15f}）")
    save_json("M_matrix.json", {"M_times_24": (24 * M).round(12).tolist(), "labels": NAMES4,
                                "closure_leak": leak, "diag_error": float(np.max(np.abs(C - Cdiag)))})
    return M


def S_block(M, x, y, z):
    """S(x, y, z) = Σ_ab x_a y_b z_a M_ab e_b（C_abcd = δ_ac δ_bd M_ab のときのサンドイッチ）。"""
    return y * (M.T @ (x * z))


def part2_bases(M):
    header("[2] 多殻のスケーリングの底（検証 I の定義）と、別の定義との比較")
    log("    定義：P を 1 つのブロックの単位ベクトル、u = û_O8 とする。挿入位置の異なる 3 つの断片")
    log("      1 体：S(P,u,u), S(u,P,u), S(u,u,P)    2 体：S(P,P,u), S(P,u,P), S(u,P,P)    3 体：S(P,P,P)")
    log("    のグラム行列 G（3×3、(3/32)^2 で割る）を作る。コヒーレントな積摂動 P^{⊗K} では、各断片が殻ごとに積に")
    log("    分かれるので、K 殻のグラム行列は G の成分ごとの K 乗になり、大 K の伸びの底は sqrt(max|G_ij|)。")
    n0 = 3 / 32
    out = {}
    for nm, i in (("t", 0), ("xyz", 1), ("R", 2), ("Q", 3)):
        P = np.zeros(4); P[i] = 1
        g = lambda L: np.array([[a @ b for b in L] for a in L]) / n0**2
        G1 = g([S_block(M, P, U4, U4), S_block(M, U4, P, U4), S_block(M, U4, U4, P)])
        G2 = g([S_block(M, P, P, U4), S_block(M, P, U4, P), S_block(M, U4, P, P)])
        b1 = float(np.sqrt(np.abs(G1).max())); b2 = float(np.sqrt(np.abs(G2).max()))
        b3 = float(np.linalg.norm(S_block(M, P, P, P)) / n0)
        # 別の定義：1 層で断片を全部足したノルム（K=1 の全体量。大 K の底ではない）
        T = lambda v: v * (M.T @ (v * v))
        h = 1e-3
        tot1 = np.linalg.norm((T(U4 + h * P) - T(U4 - h * P)) / (2 * h)) / n0
        tot2 = np.linalg.norm((T(U4 + h * P) + T(U4 - h * P) - 2 * T(U4)) / (2 * h * h)) / n0
        log(f"    {nm:>3}: b1 = {b1:.12f}, b2 = {b2:.12f}, b3 = {b3:.12f}   | 別定義（1 層の総和）: 1 体 {tot1:.6f}, 2 体 {tot2:.6f}")
        out[nm] = {"b1": b1, "b2": b2, "b3": b3}
    log(f"    4/3 = {4/3:.12f}, (4/3)√(2/3) = {4/3*np.sqrt(2/3):.12f}, 4/9 = {4/9:.12f}")
    log("    注：本文の底は大 K の伸びの底（グラム行列の最大成分）。1 層の総和とは別の量であり、本文にこの定義を書く。")
    p = float(np.log(1.5) / (2 * np.log(4 / 3)))
    Kc = float(np.log(1e3) / np.log(4 / 3))
    log(f"    p = ln(3/2)/(2 ln(4/3)) = {p:.12f}, K_c(ε=1e-3) = {Kc:.6f}, (2/3)^(K_c/2) = 1/{1/(2/3)**(Kc/2):.6f}, "
        f"ε²(4/9)^K_c = {1e-6*(4/9)**Kc:.4e}")
    out["p"] = p; out["Kc_eps1e-3"] = Kc
    save_json("multishell_bases.json", out)


def F_K(x, M, K):
    y = x * x
    for ax in range(K):
        y = np.moveaxis(np.tensordot(M, y, axes=([0], [ax])), 0, ax)   # (M^T y)_a = Σ_b M_ba y_b
    z = x * y
    return z / np.linalg.norm(z)


def init_K(K):
    eR = np.array([0, 0, 1.0, 0]); eQ = np.array([0, 0, 0, 1.0])
    uK, eRK, eQK = U4, eR, eQ
    for _ in range(K - 1):
        uK = np.multiply.outer(uK, U4); eRK = np.multiply.outer(eRK, eR); eQK = np.multiply.outer(eQK, eQ)
    x = uK + 1e-3 * (eRK + eQK)
    return x / np.linalg.norm(x), uK, eRK, eQK


def run_G2(M, K, kap, nmax):
    """2 ステップ緩和 G_κ^(2)(x) = normalize((1−κ)x + κ F(F(x)))。各段の (|c_R|, |c_Q|, 最小の非零 |x|) を返す。"""
    x, uK, eRK, eQK = init_K(K)
    rows = []
    for n in range(nmax + 1):
        nz = np.abs(x)[np.abs(x) > 0]
        rows.append((abs(np.sum(x * eRK)), abs(np.sum(x * eQK)), float(nz.min()),
                     "*".join(NAMES4[i] for i in np.unravel_index(np.argmax(np.abs(x)), x.shape))))
        x = (1 - kap) * x + kap * F_K(F_K(x, M, K), M, K)
        x = x / np.linalg.norm(x)
    return rows


def part3_multishell(M):
    header("[3] 多殻 O8^{⊗K} の 2 ステップ緩和 G_κ^(2)：K=1..9、κ ∈ {0.4832, 0.6408, 0.7000}、n ≤ 3000")
    log("    初期値：û_O8^{⊗K} + 1e-3 (e_R^{⊗K} + e_Q^{⊗K}) を単位ノルムにしたもの（検証 M・N と同じ）")
    log(f"   {'K':>2} | {'κ':>6} | {'n':>5} | {'|c_R|':>10} | {'|c_Q|':>10} | {'|c_Q|/|c_R|':>12} | {'|c_R|^2':>9} | {'min|x|>0':>9} | 最大成分")
    summary = {}
    for K in range(1, 10):
        for kap in (0.4832, 0.6408, 0.7000):
            rows = run_G2(M, K, kap, 3000)
            for n in (150, 300, 1000, 3000):
                cR, cQ, mn, dom = rows[n]
                ratio = cQ / cR if cR > 0 else float("inf")
                log(f"   {K:2d} | {kap:6.4f} | {n:5d} | {cR:10.6f} | {cQ:10.6f} | {ratio:12.6g} | {cR*cR:9.6f} | {mn:9.1e} | {dom}")
            summary[f"{K}_{kap}"] = [(r[0], r[1]) for r in rows]
    log("    注：min|x|>0 が 1e-300 を下回る行は、成分が非正規化数まで潰れており、その後の値は数値的に信頼できない。")
    # 図 6(b) のデータ：K=2..7、κ=0.4832、n ≤ 1000 の |c_Q|/|c_R|
    rows_out = []
    for n in range(1001):
        rows_out.append([n] + [summary[f"{K}_0.4832"][n][1] / summary[f"{K}_0.4832"][n][0] for K in (2, 3, 4, 5, 6, 7)])
    save_csv("fig6b_ratio_K2to7_kappa0.4832.csv", ["n", "K2", "K3", "K4", "K5", "K6", "K7"], rows_out)
    return summary


def part4_odd(M, summary):
    header("[4] 奇数殻の一時的な滞在：|c_Q|/|c_R| − √2| < 0.05 の区間、その区間の値、離脱")
    log("    （本文では「アトラクタではなく一時的な滞在」の根拠として使う。比の閉じた式の照合は記録のみで、本文には入れない）")
    res = {}
    for K in (3, 5, 7, 9):
        for kap in (0.4832, 0.6408, 0.7000):
            r = np.array([q / c if c > 0 else np.inf for c, q in summary[f"{K}_{kap}"]])
            on = np.where(np.abs(r - np.sqrt(2)) < 0.05)[0]
            s0 = int(on[0]); e0 = s0
            while e0 + 1 < len(r) and abs(r[e0 + 1] - np.sqrt(2)) < 0.05:
                e0 += 1
            mid = (s0 + e0) // 2
            log(f"    K={K} κ={kap:.4f}: 滞在 n={s0}..{e0}（{e0 - s0} 段）、中央 n={mid} の比 {r[mid]:.12f}、"
                f"n=3000 の比 {r[3000]:.6g}")
            res[f"{K}_{kap}"] = {"start": s0, "end": e0, "mid_ratio": float(r[mid])}
    log("    記録：滞在中の比と √(2·3^K/(3^K−1)) の比較（K=3..11、κ=0.6408、滞在の中央）")
    for K in (3, 5, 7, 9, 11):
        nmax = 500
        rows = run_G2(M, K, 0.6408, nmax) if K == 11 else None
        if rows is None:
            c, q = summary[f"{K}_0.6408"][(res[f"{K}_0.6408"]["start"] + res[f"{K}_0.6408"]["end"]) // 2]
        else:
            c, q = rows[nmax][0], rows[nmax][1]
        f = np.sqrt(2 * 3**K / (3**K - 1))
        log(f"      K={K:2d}: 比 {q/c:.15f}, 式 {f:.15f}, 差 {q/c - f:+.2e}")
    log("    注：滞在が終わる段は丸め誤差がきっかけで、実行ごとに変わりうる（再現性のある量ではない）。本文には載せない。")
    save_json("odd_shell_dwell.json", res)


# =========================================================================== 54D の 2 行写像
def part5_54d():
    header("[5] 54D の 2 行写像（式 1）：既公開の U* と基底をデータとして使い、縮約は自前の einsum")
    import hexagon_exp6_54d_kappa_v0 as m
    import hexagon_exp10_54d_symmetry_restricted_v0 as e10
    Bf = e10.base_f()
    Bcc = [e10.base_cd(c, c, False) for c in range(3)]
    pairs = [(0, 1), (0, 2), (1, 2)]
    B0 = [e10.base_cd(c, d, False) for c, d in pairs]
    B1 = [e10.base_cd(c, d, True) for c, d in pairs]
    basis = [Bf] + Bcc + B0 + B1
    G = np.array([[np.sum(X * Y) for Y in basis] for X in basis])
    log(f"    基底のグラム行列の対角 = {np.round(np.diag(G), 12).tolist()}、非対角の max = {np.max(np.abs(G - np.diag(np.diag(G)))):.2e}")

    def T_of(a, Y):
        T = a * Bf + sum(Y[c, c].real * Bcc[c] for c in range(3))
        for k, (c, d) in enumerate(pairs):
            T = T + 2 * Y[c, d].real * B0[k] + 2 * Y[c, d].imag * B1[k]
        return T

    def coords(T):
        v = np.linalg.solve(G, np.array([np.sum(T * X) for X in basis]))
        Y = np.zeros((3, 3), complex)
        for c in range(3):
            Y[c, c] = v[1 + c]
        for k, (c, d) in enumerate(pairs):
            Y[c, d] = (v[4 + k] + 1j * v[7 + k]) / 2; Y[d, c] = np.conj(Y[c, d])
        return v[0], Y

    U = m.build_54()
    aU, YU = coords(U)
    log(f"    U* の座標：a* = {aU:.12f}、Y* の対角 = {np.round(np.diag(YU).real, 12).tolist()}、r* = a*/y* = {aU / YU[0, 0].real:.12f}")
    s = np.sqrt
    tests = [
        (s(2) / 7, np.array([[s(3), s(5) + 1j * s(7), s(11) - 1j * s(13)], [s(5) - 1j * s(7), -s(17), s(19) + 1j * s(23)],
                             [s(11) + 1j * s(13), s(19) - 1j * s(23), s(29) / 3]]) / 10),
        (-s(3) / 5, np.array([[1, 0.5j, 0], [-0.5j, -s(2), s(3) / 4], [0, s(3) / 4, 0.25]])),
        (0.0, np.diag([1.0, -s(2), s(5)]).astype(complex)),
    ]
    worst = 0.0
    for i, (a, Y) in enumerate(tests):
        T = T_of(a, Y)
        nf_err = abs(np.sum(T * T) - (120 * a * a + 8 * np.trace(Y @ Y).real))
        ap = -2.5 * a**3 - np.trace(Y @ Y @ Y).real / 54
        Yp = -(5 / 6) * a * (Y @ Y) + (Y @ Y @ Y) / 90
        TT = tri(T)
        err = np.linalg.norm(TT - T_of(ap, Yp)) / np.linalg.norm(TT)
        worst = max(worst, err)
        log(f"    照合 {i}：||T||^2 と 120a²+8Tr(Y²) の差 = {nf_err:.2e}、||Tri(T) − T(a',Y')|| / ||Tri(T)|| = {err:.3e}")
    log(f"    最大の相対誤差 = {worst:.3e}（本文では「1e-15 以下」と書く）")


def map_diag(a, y):
    return -2.5 * a**3 - np.sum(y**3) / 54, -(5 / 6) * a * y**2 + y**3 / 90


def nrm(a, y):
    return np.sqrt(120 * a * a + 8 * np.sum(y * y))


def step_G(a, y, kap):
    ap, yp = map_diag(a, y)
    nt = nrm(ap, yp)
    a = (1 - kap) * a + kap * ap / nt
    y = (1 - kap) * y + kap * yp / nt
    nn = nrm(a, y)
    return a / nn, y / nn


def part6_fixed_points():
    header("[6] 2 行写像の固定点・接乗数（対角の世代座標）・安定上限 κ_c（sympy）")
    log("    定理 1 の証明：固定点 f(v) = λ v で y_i ≠ 0 なら、y_i は 2 次式 y²/90 − (5/6) a y − λ = 0 の根。")
    log("    この 2 次式は 3 世代で共通なので、0 でない異なる値は高々 2 個。3 つすべて異なる固定点は存在しない。")
    a, y1, y2, y3, u = sp.symbols("a y1 y2 y3 u", real=True)
    f = lambda A, Y: [sp.Rational(-5, 2) * A**3 - sum(yy**3 for yy in Y) / 54] + \
                     [sp.Rational(-5, 6) * A * yy**2 + yy**3 / 90 for yy in Y]
    cands = {}
    for label, pat in (("(1,0,0)", (1, 0, 0)), ("(1,1,0)", (1, 1, 0)), ("(1,1,1) U*", (1, 1, 1)), ("(1,-1,0)", (1, -1, 0))):
        fv = f(a, pat)
        lam_expr = fv[1]                                     # y1 = 1 の成分
        eqs = [sp.expand(fv[0] - a * lam_expr)] + [sp.expand(fv[1 + i] - pat[i] * lam_expr) for i in range(3)]
        sols = sp.solve([e for e in eqs if e != 0], a, dict=True)
        for sol in sols:
            av = complex(sp.N(sol[a]))
            if abs(av.imag) > 1e-12:
                continue
            lam = float(sp.N(lam_expr.subs(sol)))
            if lam > 0:
                cands.setdefault(label, (av.real, pat, lam))
    # 非縮退 (1,1,u)
    fv = f(a, (1, 1, u))
    sols = sp.solve([sp.expand(fv[0] - a * fv[1]), sp.expand(fv[3] - u * fv[1])], [a, u], dict=True)
    for sol in sols:
        av, uv = complex(sp.N(sol[a])), complex(sp.N(sol[u]))
        if abs(av.imag) < 1e-12 and abs(uv.imag) < 1e-12 and abs(uv.real - 1) > 1e-6 and abs(uv.real) > 1e-6:
            lam = float(sp.N(fv[1].subs(sol)))
            if lam > 0:
                cands["(1,1,u)"] = (av.real, (1, 1, uv.real), lam)
    vv = [a, y1, y2, y3]
    J = sp.Matrix(f(a, (y1, y2, y3))).jacobian(sp.Matrix(vv))
    W = np.diag([120.0, 8.0, 8.0, 8.0])
    out = []
    for label, (av, pat, lam) in cands.items():
        p = np.array([av, *pat], float)
        Jn = np.array(J.subs({a: av, y1: pat[0], y2: pat[1], y3: pat[2]}).evalf(), dtype=float) / lam
        P = np.eye(4) - np.outer(p, p @ W) / (p @ W @ p)
        ev = sorted(float(e.real) for e in np.linalg.eigvals(P @ Jn @ P) if abs(e) > 1e-9)
        mu_r = ev[0]
        kc = float(2 / (1 - mu_r)) if mu_r < 0 else None
        lam_unit = lam / (p @ W @ p)
        # 世代比の平面 (y2/y1, y3/y1) での位置：世代の並べ替えで移る点をすべて載せる（y1 ≠ 0 のもの）
        import itertools
        proj = sorted({(round(q[1] / q[0], 12), round(q[2] / q[0], 12)) for q in itertools.permutations(pat) if q[0] != 0})
        log(f"    {label:11s}: a/y1 = {av:+.10f}、y = {tuple(round(v, 8) for v in pat)}、λ_unit = {lam_unit:.10f}、"
            f"対角方向の接乗数 = {[round(e, 8) for e in ev]}、κ_c = {kc}")
        out.append({"label": label, "r": av, "y": list(pat), "lambda_unit": lam_unit, "mu_diag": ev,
                    "mu_r": mu_r, "kappa_c": kc, "plane_xy": proj})
    log(f"    16/29 = {16/29:.12f}")
    save_json("fixed_points.json", out)
    return {d["label"]: d for d in out}


def series_diag(y0, r0, kap, nmax):
    a = r0 * 1.0; y = np.array(y0, float)
    n0 = nrm(a, y); a /= n0; y = y / n0
    rows = []
    for n in range(nmax + 1):
        ys = np.sort(np.abs(y))[::-1]
        rows.append((n, ys[1] / ys[0], ys[2] / ys[0], a / y[0]))
        a, y = step_G(a, y, kap)
    return rows


def z3(eps, phi):
    return sorted([1 + eps * np.cos(2 * np.pi * k / 3 + phi) for k in range(3)], reverse=True)


def part7_hierarchy(fps):
    header("[7] 鞍型軌道の階層（検証 E）・Phase I/II（検証 F）を自前の反復で再計算し、図 2〜4 のデータを出力")
    log("    初期値：Y0 = y* diag(1 + ε cos(2πk/3 + φ))（大きい順）、a0 = −y0[0]/5（U* の比）。G_κ は単位ノルムで反復。")
    # 引用した入力値（Part XI、DOI 10.5281/zenodo.24640679）：本稿では計算せず、そのまま使う
    windows = {"source": "Part XI, doi:10.5281/zenodo.24640679",
               "lepton_side_candidate": [0.4700, 0.4965], "lepton_center": 0.4832,
               "quark_side": [0.6400, 0.6415], "quark_center": 0.6408}
    save_json("partXI_windows_cited.json", windows)
    for k_, (lo, hi) in (("レプトン側", windows["lepton_side_candidate"]), ("クォーク側", windows["quark_side"])):
        side = ["Phase I" if hi < fps["(1,1,1) U*"]["kappa_c"] else
                ("Phase II" if lo > fps["(1,1,1) U*"]["kappa_c"] and hi < fps["(1,0,0)"]["kappa_c"] else "境界をまたぐ")]
        log(f"    Part XI の{k_}の窓 [{lo}, {hi}]：窓全体が {side[0]}"
            f"（16/29 = {fps['(1,1,1) U*']['kappa_c']:.6f}、κ_c(1,0,0) = {fps['(1,0,0)']['kappa_c']:.6f}）")
    rows = series_diag(z3(1e-3, 0.330 * np.pi), -0.2 * z3(1e-3, 0.330 * np.pi)[0], 0.25, 120)
    hit = next(r for r in rows if r[1] < 1e-2)
    log(f"    E：κ=0.25、φ=0.330π、ε=1e-3：y2/y1 < 1e-2 となる最初の n = {hit[0]}：y2/y1 = {hit[1]:.4e}、y3/y1 = {hit[2]:.4e}")
    for n in (61, 80, 120):
        log(f"       n={n:3d}：y2/y1 = {rows[n][1]:.4e}、y3/y1 = {rows[n][2]:.4e}、R32 = y3/y2 = {rows[n][2]/rows[n][1]:.6f}")
    save_csv("fig3b_kappa0.25_phi0.330pi.csv", ["n", "y2/y1", "y3/y1", "a/y1"], rows)
    y0 = z3(1e-3, 0.32 * np.pi)
    for lab, kap in (("lepton", 0.4832), ("quark", 0.6408)):
        rows = series_diag(y0, -0.2 * y0[0], kap, 200)
        log(f"    F {lab} κ={kap}：" + "、".join(f"n={n}: {rows[n][1]:.3e} / {rows[n][2]:.3e}" for n in (25, 50, 100, 200)))
        save_csv(f"fig3a_{lab}_kappa{kap}.csv", ["n", "y2/y1", "y3/y1", "a/y1"], rows[:61])
    log("    → レプトン側（Phase I）も (1,0,0) へ流れる。n=25 での階層の深さの違いは、同じ n での減衰の速さの違い。")
    # A4 部分空間（y1=y2=y3）での r = a/y
    for kap in (0.4832, 0.5400, 0.5600, 0.6408):
        rows = series_diag([1.0, 1.0, 1.0], -0.2 + 1e-6, kap, 600)
        log(f"    A4 部分空間 κ={kap:.4f}：r(599) = {rows[599][3]:+.6f}、r(600) = {rows[600][3]:+.6f}")
        if kap in (0.4832, 0.6408):
            save_csv(f"fig4b_A4_kappa{kap}.csv", ["n", "r"], [(r[0], r[3]) for r in rows[:81]])
    # 図 2：世代比の平面での軌道（κ=0.25、初期値 (1, s, t)、s,t ∈ {−0.9, −0.6, …, 0.9}、a0 ∈ {−0.2, −0.12}）
    orbit_rows = []
    oid = 0
    for s_ in np.linspace(-0.9, 0.9, 7):
        for t_ in np.linspace(-0.9, 0.9, 7):
            for r0 in (-0.2, -0.12):
                a = r0; y = np.array([1.0, s_, t_])
                n0 = nrm(a, y); a /= n0; y = y / n0
                for n in range(201):
                    px, py = y[1] / y[0], y[2] / y[0]
                    if abs(px) > 1.6 or abs(py) > 1.6:
                        break
                    orbit_rows.append((oid, n, px, py))
                    a, y = step_G(a, y, 0.25)
                oid += 1
    save_csv("fig2_orbits_kappa0.25.csv", ["orbit", "n", "y2/y1", "y3/y1"], orbit_rows)
    log(f"    図 2 の軌道：{oid} 本（κ=0.25、200 段まで、|比| > 1.6 で打ち切り）")


# =========================================================================== ログからの読み取り（図 1(a)・図 5）
def part8_logs():
    header("[8] 検証 C・H・J・K のログから、図 1(a) と図 5 の値を読み取る（手で写さない）")
    C = open("results/tri_loop_2body_vertex_54d_v0.txt", encoding="utf-8").read()

    def grab(pat):
        m_ = re.search(pat, C)
        assert m_, pat
        return float(m_.group(1))
    vert = {
        "B(u0,u0)": {"u0": grab(r"B\(u0, u0\) / lam = u0:\S+ \(([-0-9.]+)\)")},
        "B(u0,vp)": {"vp": grab(r"B\(u0, vp\) / lam = vp:\S+ \(([-0-9.]+)\)")},
        "B(vp,vp)": {"u0": grab(r"B\(vp, vp\) / lam = u0:\S+ \(([-0-9.]+)\)"), "vp": grab(r"B\(vp, vp\) / lam = .*vp:([-0-9.]+)")},
        "B(u0,L)": {"L": grab(r"B\(u0, L_b\) / lam: scalar=\S+ \(([-0-9.]+)\)")},
        "B(vp,L)": {"L": grab(r"B\(vp, L_b\) / lam: scalar=([-0-9.]+)")},
        "B(L,L)": {"u0": grab(r"E8 x E8 -> u0: coeff = \S+ \(([-0-9.]+)\)"), "vp": grab(r"E8 x E8 -> vp: coeff = ([-0-9.]+)"),
                   "L_dabc": grab(r"E8 x E8 -> E8: coeff = ([-0-9.]+)")},
    }
    s5 = np.sqrt(5)
    exact = {("B(vp,vp)", "u0"): -21 / 4, ("B(vp,vp)", "vp"): 39 * s5 / 20, ("B(vp,L)", "L"): -57 * s5 / 40,
             ("B(L,L)", "u0"): 33 / 8, ("B(L,L)", "vp"): -57 * s5 / 40, ("B(L,L)", "L_dabc"): 27 * s5 / 20,
             ("B(u0,u0)", "u0"): 6.0, ("B(u0,vp)", "vp"): -21 / 4, ("B(u0,L)", "L"): 33 / 8}
    for (k1, k2), ex in exact.items():
        log(f"    {k1:9s} → {k2:7s}: ログ {vert[k1][k2]:+.10f}、式 {ex:+.10f}、差 {vert[k1][k2] - ex:+.1e}")
    save_json("fig1a_vertex_from_logC.json", vert)

    H = open("results/tri_loop_42d_sm_matrix_map_v0.txt", encoding="utf-8").read().splitlines()
    J = open("results/tri_loop_sm_QL_coexistence_v0.txt", encoding="utf-8").read().splitlines()
    K = open("results/tri_loop_54d_su5_to_sm_breaking_v0.txt", encoding="utf-8").read().splitlines()

    def mu_list(line, key):
        seg = line.split(key, 1)[1]
        return [float(v) for v in seg[seg.index("[") + 1: seg.index("]")].split(",")]
    h_color = next(mu_list(l, "5D mu=") for l in H if "a3=-0.72904" in l and "5D mu=" in l)
    h_weak = next(mu_list(l, "5D mu=") for l in H if "a2=-0.83794" in l and "5D mu=" in l)
    i2 = next(i for i, l in enumerate(J) if l.startswith("Case 2"))
    j_mus = [mu_list(l, "4D mu=") for l in J[:i2] if "4D mu=" in l]
    j_case2 = [l.strip() for l in J[i2:] if "closure max_leak" in l or "NOT CLOSED" in l]
    k_mus = [float(l.split("|")[1]) for l in K if re.match(r"^\s+\d \|\s+[-+]\d", l)]
    traj = {}
    cur = None
    for l in K:
        mm = re.search(r"kappa = ([0-9.]+) \(X/Y suppressed", l)
        if mm:
            cur = mm.group(1); traj[cur] = []; continue
        if cur is not None and re.match(r"^\s+\d+ \|", l):
            c = [x.strip() for x in l.split("|")]
            if c[6] != "nan":
                traj[cur].append([int(c[0]), float(c[6]), float(c[7])])
    log(f"    H：カラー側の固定点の乗数 {h_color}、弱い側 {h_weak}")
    log(f"    J Case 1：共存点の乗数 {j_mus}")
    log(f"    J Case 2：{j_case2}")
    log(f"    K：U* の 9 個の乗数 {k_mus}")
    log(f"    K：sin²θ_W の軌道（κ ごとの点数）{ {k: len(v) for k, v in traj.items()} }")
    save_json("fig5_from_logs_HJK.json", {"H_color": h_color, "H_weak": h_weak, "J_case1": j_mus,
                                          "J_case2_lines": j_case2, "K_mu": k_mus, "K_traj": traj})


GROUPS = {
    "blocks": "[1][2] 八元数の 4 ブロックとスケーリングの底（数秒）",
    "multishell": "[3][4] 多殻の 2 ステップ緩和と奇数殻の滞在（約 7 分。重い）",
    "map54": "[5] 54D の 2 行写像の照合（数秒）",
    "fixed": "[6][7] 固定点・階層・Phase I/II と図 2〜4 のデータ（数十秒）",
    "logs": "[8] 検証 C・H・J・K のログの読み取り（即時）",
}


def main():
    """使い方：python3 tri_loop_rapidH_independent_audit_v0.py <group> [<group> ...]
    group は blocks / multishell / map54 / fixed / logs。部分ごとに単独で実行でき、
    ログは results/tri_loop_rapidH_independent_audit_v0_<group>.txt に書く（引数なしは全部を順に実行）。"""
    global _lines
    groups = sys.argv[1:] or list(GROUPS)
    for g in groups:
        assert g in GROUPS, f"unknown group {g}: choose from {list(GROUPS)}"
    import scipy
    import matplotlib
    for g in groups:
        _lines = []
        t0 = time.time()
        log(f"Rapid Report H: independent audit and figure data, group '{g}' = {GROUPS[g]}")
        log("Claude Code, 2026-12-02. No random numbers.")
        header("[0] 実行環境")
        log(f"    Python {sys.version.split()[0]}、numpy {np.__version__}、scipy {scipy.__version__}、sympy {sp.__version__}、"
            f"matplotlib {matplotlib.__version__}、{platform.platform()}")
        if g == "blocks":
            M = part1_blocks()
            part2_bases(M)
        elif g == "multishell":
            M = part1_blocks()          # M は毎回自前で計算し直す（数秒）
            summary = part3_multishell(M)
            part4_odd(M, summary)
        elif g == "map54":
            part5_54d()
        elif g == "fixed":
            fps = part6_fixed_points()
            part7_hierarchy(fps)
        elif g == "logs":
            part8_logs()
        log(f"\n所要時間 {time.time() - t0:.1f} s（この行だけは実行ごとに変わる）")
        with open(OUT.replace(".txt", f"_{g}.txt"), "w", encoding="utf-8") as f:
            f.write("\n".join(_lines) + "\n")


if __name__ == "__main__":
    main()
