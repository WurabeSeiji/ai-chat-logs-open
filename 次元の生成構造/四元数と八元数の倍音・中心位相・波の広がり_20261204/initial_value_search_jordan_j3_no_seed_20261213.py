#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""初期値探索：J_3(K) の単位元込みの構造テンソル c を、種なしで Tri にかけ続ける（2026-12-13）。

対象：K = R, C, H, O（dK = 1, 2, 4, 8）のエルミート 3×3 行列のジョルダン代数 J_3(K)。次元 n = 3 + 3 dK = 6, 9, 15, 27。
初期値：トレース形式 tr(X∘Y) について正規直交な基底での構造テンソル c_abc = <e_a∘e_b, e_c>（完全対称）。種なし。
演算：Tri(T)_ijk = Σ_pq r T_ipq T_qjr T_rpk。正規化なし、割り算なし、乱数なし。Tri は変えていない。

成分に √2 が入る（対角でない基底 3 個の積 ±√2/4）ので、有理数しか置けない多倍長エンジンは使わず、
整数と √2 の組 a + b√2 でそのまま厳密に計算する。

手順：
  1. c を a + b√2 の形で厳密に作る（4c が整数の組になる）。完全対称であることを確かめる。
  2. 5 個の配列 W0 = e⊗e⊗e、W1 = e_i δ_jk、W2 = e_j δ_ik、W3 = e_k δ_ij、W4 = 4c（e は単位元の成分）について、
     3 重線形の Tri3(Wa, Wb, Wc) を 125 通り全部、厳密に計算し、どれも 5 個の有理数係数の和に「全成分で誤差 0」で
     戻ることを確かめる。これで「5 個の張る空間は Tri で閉じている」が厳密に言え、Tri は 5 変数の 3 次の写像になる。
  3. 5 変数の写像を、有理数で厳密に EXACT_STEPS 歩。続けて多倍長（mpmath、2 通りの精度）で LONG_STEPS 歩。
     精度を 2 通りにするのは、丸めで結果が変わっていないかを見るため。
  4. 検算：倍精度の配列そのものに Tri を 3 歩かけ、5 変数の写像と比べる。

読出し（状態は変えない。比を作るのは読出しだけ）：
  互いに直交する 5 個 eee、e⊗Π（脚 1, 2, 3、Π = δ − ee/3）、c0（c のトレース 0 部分）での係数 y と、
  それぞれの 2 乗ノルムの割合 w。

使い方：python3 initial_value_search_jordan_j3_no_seed_20261213.py
出力：results/initial_value_search_jordan_j3_no_seed_20261213.txt、.json、_trajectory_dK<d>.tsv
"""
import itertools
import json
import math
import pathlib
import sys
import time
from fractions import Fraction

import mpmath
import numpy as np

sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "三次元正方配列の積と自己無撞着_20261127"))
from bm_product_algebra_tables_v0 import make_mult_table  # noqa: E402

RESDIR = HERE / "results"
STEM = "initial_value_search_jordan_j3_no_seed_20261213"
EXACT_STEPS = 8
LONG_STEPS = 5000
PRECS = (1024, 4096)
LINES = []
RES = {}


def log(s=""):
    print(s, flush=True)
    LINES.append(s)


# ---------------------------------------------------------------- 1. c を厳密に作る

def build(dK):
    """4c = A + B√2（整数の配列の組）、単位元の成分 e（整数）、n。"""
    Tk = np.ones((1, 1, 1), dtype=np.int64) if dK == 1 else np.array(make_mult_table(dK), dtype=np.int64)
    conj = np.ones(dK, dtype=np.int64)
    conj[1:] = -1
    basis, offdiag = [], []
    for i in range(3):
        X = np.zeros((3, 3, dK), dtype=np.int64)
        X[i, i, 0] = 1
        basis.append(X)
        offdiag.append(False)
    slot = [("d", i) for i in range(3)]
    for i, j in ((0, 1), (0, 2), (1, 2)):
        for a in range(dK):
            X = np.zeros((3, 3, dK), dtype=np.int64)        # 正規化していない基底（ノルムの 2 乗は 2）
            X[i, j, a] = 1
            X[j, i, a] = conj[a]
            basis.append(X)
            offdiag.append(True)
            slot.append(("o", i, j, a))
    n = len(basis)

    def mmul(X, Y):
        return np.einsum("ija,jkb,abc->ikc", X, Y, Tk)

    A = np.zeros((n, n, n), dtype=np.int64)
    B = np.zeros((n, n, n), dtype=np.int64)
    for a in range(n):
        for b in range(n):
            P2 = mmul(basis[a], basis[b]) + mmul(basis[b], basis[a])     # 2 × (X∘Y)、整数
            # エルミートに閉じること
            for i in range(3):
                assert np.all(P2[i, i, 1:] == 0)
                for j in range(3):
                    assert np.all(P2[j, i] == conj * P2[i, j])
            rebuilt = np.zeros_like(P2)
            for c in range(n):
                m2 = P2[slot[c][1], slot[c][1], 0] if slot[c][0] == "d" else P2[slot[c][1], slot[c][2], slot[c][3]]
                rebuilt += m2 * basis[c]
                if m2 == 0:
                    continue
                # 正規直交基底での成分：c = (m2/2) × n_c/(n_a n_b)、n = 1（対角）か √2（対角でない）
                na, nb, nc = offdiag[a], offdiag[b], offdiag[c]
                if not na and not nb and not nc:
                    A[a, b, c] = 2 * m2                      # 係数 1
                elif na and nb and not nc:
                    A[a, b, c] = m2                          # 1/(√2√2) = 1/2
                elif (na != nb) and nc:
                    A[a, b, c] = 2 * m2                      # √2/√2 = 1
                elif na and nb and nc:
                    B[a, b, c] = m2                          # √2/(√2√2) = √2/2
                else:
                    raise AssertionError(("unexpected nonzero", a, b, c, int(m2)))
            assert np.all(rebuilt == P2)
    for p in itertools.permutations(range(3)):               # 完全対称
        assert np.all(A == A.transpose(p)) and np.all(B == B.transpose(p))
    e = np.zeros(n, dtype=np.int64)
    e[:3] = 1
    # e が単位元であること：c_abk e_k = δ_ab
    assert np.all(np.einsum("abk,k->ab", A, e) == 4 * np.eye(n, dtype=np.int64)) and np.all(np.einsum("abk,k->ab", B, e) == 0)
    return A, B, e, n


# ---------------------------------------------------------------- 2. 5 個の張る空間で閉じることと、写像の係数

def tri3(X, Y, Z):
    """Tri3(X,Y,Z)_ijk = Σ X_ipq Y_qjr Z_rpk。X などは (A,B) で A + B√2。"""
    def E(x, y, z):
        return np.einsum("ipq,qjr,rpk->ijk", x, y, z, optimize=True)
    (a1, b1), (a2, b2), (a3, b3) = X, Y, Z
    RA = E(a1, a2, a3) + 2 * (E(a1, b2, b3) + E(b1, a2, b3) + E(b1, b2, a3))
    RB = E(a1, a2, b3) + E(a1, b2, a3) + E(b1, a2, a3) + 2 * E(b1, b2, b3)
    return RA, RB


def solve_fraction(M, v):
    n = len(v)
    M = [[Fraction(x) for x in row] + [Fraction(v[i])] for i, row in enumerate(M)]
    for c in range(n):
        piv = next(r for r in range(c, n) if M[r][c] != 0)
        M[c], M[piv] = M[piv], M[c]
        M[c] = [x / M[c][c] for x in M[c]]
        for r in range(n):
            if r != c and M[r][c] != 0:
                M[r] = [x - M[r][c] * y for x, y in zip(M[r], M[c])]
    return [M[i][n] for i in range(n)]


def reduced_map(A, B, e, n):
    """Γ[a][b][c] = [γ0..γ4]：Tri3(Wa,Wb,Wc) = Σ_d γ_d W_d。全成分で誤差 0 を確かめる。"""
    d = np.eye(n, dtype=np.int64)
    Z = np.zeros((n, n, n), dtype=np.int64)
    W = [(np.einsum("i,j,k->ijk", e, e, e), Z), (np.einsum("i,jk->ijk", e, d), Z),
         (np.einsum("j,ik->ijk", e, d), Z), (np.einsum("k,ij->ijk", e, d), Z), (A, B)]
    bpos = tuple(np.argwhere(B != 0)[0])
    gram = [[int(np.sum(W[a][0] * W[b][0])) for b in range(4)] for a in range(4)]
    G = [[[None] * 5 for _ in range(5)] for _ in range(5)]
    for a, b, c in itertools.product(range(5), repeat=3):
        RA, RB = tri3(W[a], W[b], W[c])
        g4 = Fraction(int(RB[bpos]), int(B[bpos]))
        # A の側：RA − g4·A = Σ_{d<4} γ_d W_d（分母を払って整数で確かめる）
        den = g4.denominator
        rest = den * RA - g4.numerator * A
        rhs = [Fraction(int(np.sum(rest * W[k][0])), den) for k in range(4)]
        g = solve_fraction(gram, rhs) + [g4]
        L = 1
        for x in g:
            L = L * x.denominator // math.gcd(L, x.denominator)
        L = int(L)
        chkA = L * RA - sum(int(g[k] * L) * W[k][0] for k in range(5))
        chkB = L * RB - int(g[4] * L) * B
        assert not chkA.any() and not chkB.any(), ("not closed", a, b, c)
        G[a][b][c] = g
    return G


def step(G, x):
    zero = x[4] * 0                                          # 入力と同じ型の 0（有理数なら有理数のまま）
    out = [zero, zero, zero, zero, zero]
    for a in range(5):
        if x[a] == 0:
            continue
        for b in range(5):
            if x[b] == 0:
                continue
            for c in range(5):
                if x[c] == 0:
                    continue
                m = x[a] * x[b] * x[c]
                g = G[a][b][c]
                for k in range(5):
                    if g[k] != 0:
                        out[k] = out[k] + g[k] * m
    return out


def to_y(x):
    """直交する 5 個（eee、e⊗Π の脚 1,2,3、c0）での係数。T = Σ x_d W_d、W4 = 4c。"""
    return [x[0] + (x[1] + x[2] + x[3]) / 3 + 4 * x[4] / 9, x[1] + 4 * x[4] / 3, x[2] + 4 * x[4] / 3,
            x[3] + 4 * x[4] / 3, 4 * x[4]]


# ---------------------------------------------------------------- 3, 4

def run(dK):
    name = {1: "J3(R)", 2: "J3(C)", 4: "J3(H)", 8: "J3(O)"}[dK]
    t0 = time.time()
    A, B, e, n = build(dK)
    log(f"[{name}] dK = {dK}、次元 n = {n}。4c は整数と √2 の組：有理数の成分 {int(np.count_nonzero(A))} 個、√2 の成分 {int(np.count_nonzero(B))} 個。"
        f"完全対称、e は単位元（厳密）")
    G = reduced_map(A, B, e, n)
    nz = sum(1 for a, b, c in itertools.product(range(5), repeat=3) if any(G[a][b][c]))
    log(f"  5 個の張る空間は Tri で閉じている：Tri3 の 125 通り全部が、有理数係数で全成分の誤差 0（0 でない組 {nz} 通り）")
    norm2 = [Fraction(27), Fraction(3 * (n - 1)), Fraction(3 * (n - 1)), Fraction(3 * (n - 1))]
    c0A = 9 * A - 12 * (np.einsum("i,jk->ijk", e, np.eye(n, dtype=np.int64)) + np.einsum("j,ik->ijk", e, np.eye(n, dtype=np.int64))
                        + np.einsum("k,ij->ijk", e, np.eye(n, dtype=np.int64))) + 8 * np.einsum("i,j,k->ijk", e, e, e)   # 36 c0 の有理部分
    n_c0 = Fraction(int(np.sum(c0A * c0A)) + 2 * 81 * int(np.sum(B * B)), 36 * 36)
    norm2.append(n_c0)
    log(f"  ‖c0‖² = {n_c0}")
    out = {"n": n, "c0_norm2": str(n_c0), "gamma": {f"{a}{b}{c}": [str(v) for v in G[a][b][c]]
                                                   for a, b, c in itertools.product(range(5), repeat=3) if any(G[a][b][c])}}

    # 3a. 厳密
    x = [Fraction(0)] * 4 + [Fraction(1, 4)]
    exact = []
    log("  厳密（有理数）。y = 直交する 5 個での係数（eee、e⊗Π 脚1、脚2、脚3、c0）、w = 2 乗ノルムの割合")
    for tau in range(EXACT_STEPS + 1):
        y = to_y(x)
        w = [norm2[k] * y[k] * y[k] for k in range(5)]
        tot = sum(w)
        exact.append({"tau": tau, "y": [str(v) for v in y] if tau <= 3 else None,
                      "w": [float(v / tot) if tot != 0 else None for v in w]})
        if tau <= 3:
            log(f"    τ={tau}：y = ({', '.join(str(v) for v in y)})")
        log(f"    τ={tau}：w = ({', '.join('%.12f' % float(v / tot) if tot else 'nan' for v in w)})、符号 ({' '.join('+' if v > 0 else '-' if v < 0 else '0' for v in y)})")
        if tau < EXACT_STEPS:
            x = step(G, x)
    out["exact"] = exact

    # 4. 検算：倍精度の配列そのもの
    cf = (A + B * np.sqrt(2.0)) / 4.0
    T = cf.copy()
    xs = [Fraction(0)] * 4 + [Fraction(1, 4)]
    dch = []
    d = np.eye(n)
    ef = e.astype(float)
    Wf = [np.einsum("i,j,k->ijk", ef, ef, ef), np.einsum("i,jk->ijk", ef, d), np.einsum("j,ik->ijk", ef, d),
          np.einsum("k,ij->ijk", ef, d), 4 * cf]
    for tau in range(1, 4):
        T = np.einsum("ipq,qjr,rpk->ijk", T, T, T, optimize=True)
        xs = step(G, xs)
        R = sum(float(xs[k]) * Wf[k] for k in range(5))
        dch.append(float(np.max(np.abs(T - R)) / np.max(np.abs(T))))
    log(f"  検算（倍精度の配列に Tri を直接 3 歩、5 変数の写像との相対差）：{', '.join('%.1e' % v for v in dch)}")
    out["direct_float_check_relative"] = dch

    # 3b. 多倍長で長く
    traj = {}
    for prec in PRECS:
        mpmath.mp.prec = prec
        Gm = [[[[mpmath.mpf(v.numerator) / v.denominator if v != 0 else 0 for v in G[a][b][c]] for c in range(5)]
               for b in range(5)] for a in range(5)]
        nm = [mpmath.mpf(v.numerator) / v.denominator for v in norm2]
        xm = [mpmath.mpf(0)] * 4 + [mpmath.mpf(1) / 4]
        rows = []
        for tau in range(LONG_STEPS + 1):
            y = to_y(xm)
            w = [nm[k] * y[k] * y[k] for k in range(5)]
            tot = sum(w)
            if tot == 0:
                rows.append((tau, None, None, None))
                break
            rows.append((tau, [float(v / tot) for v in w], "".join('+' if v > 0 else '-' if v < 0 else '0' for v in y),
                         mpmath.nstr(mpmath.log10(tot) / 2, 12)))
            if tau < LONG_STEPS:
                xm = step(Gm, xm)
        traj[prec] = rows
    lo, hi = traj[PRECS[0]], traj[PRECS[1]]
    dev = [max(abs(a - b) for a, b in zip(r1[1], r2[1])) if r1[1] and r2[1] else None for r1, r2 in zip(lo, hi)]
    first_bad = next((i for i, v in enumerate(dev) if v is not None and v > 1e-9), None)
    sign_diff = next((i for i, (r1, r2) in enumerate(zip(lo, hi)) if r1[2] != r2[2]), None)
    log(f"  多倍長 {PRECS[0]} ビットと {PRECS[1]} ビットで {len(hi) - 1} 歩。w の差が 1e-9 を超える最初の歩：{first_bad}、符号が食い違う最初の歩：{sign_diff}")
    tsv = RESDIR / f"{STEM}_trajectory_dK{dK}.tsv"
    with open(tsv, "w") as f:
        f.write("tau\tw_eee\tw_ePi_leg1\tw_ePi_leg2\tw_ePi_leg3\tw_c0\tsigns_y\tlog10_norm\tmax_abs_w_diff_between_precisions\n")
        for r, dv in zip(hi, dev):
            if r[1] is None:
                f.write(f"{r[0]}\tzero\n")
                continue
            f.write(f"{r[0]}\t" + "\t".join("%.15e" % v for v in r[1]) + f"\t{r[2]}\t{r[3]}\t{dv:.3e}\n")
    show = [t for t in (0, 1, 2, 3, 4, 5, 6, 8, 10, 15, 20, 30, 50, 100, 200, 500, 1000, 2000, 5000) if t < len(hi)]
    log(f"  {PRECS[1]} ビットの軌道（w = eee、e⊗Π 脚1、脚2、脚3、c0 の割合／y の符号／log10‖T‖）")
    for t in show:
        r = hi[t]
        if r[1] is None:
            log(f"    τ={t}：全成分 0")
            continue
        log(f"    τ={t:5d}：w = ({', '.join('%.9f' % v for v in r[1])})  {r[2]}  log10‖T‖ = {r[3]}")
    out["long"] = {"precisions": list(PRECS), "steps_done": len(hi) - 1, "first_step_w_diff_gt_1e-9": first_bad,
                   "first_step_sign_differs": sign_diff, "tsv": tsv.name,
                   "sample": {str(t): {"w": hi[t][1], "signs": hi[t][2], "log10_norm": hi[t][3]} for t in show}}
    out["seconds"] = round(time.time() - t0, 1)
    log(f"  所要 {out['seconds']} 秒")
    log()
    RES[name] = out


def main():
    RESDIR.mkdir(exist_ok=True)
    log(f"# {STEM}.py の出力")
    log(f"# EXACT_STEPS = {EXACT_STEPS}、LONG_STEPS = {LONG_STEPS}、PRECS = {PRECS}")
    log()
    for dK in (1, 2, 4, 8):
        run(dK)
    (RESDIR / f"{STEM}.txt").write_text("\n".join(LINES) + "\n")
    (RESDIR / f"{STEM}.json").write_text(json.dumps(RES, ensure_ascii=False, indent=1))


if __name__ == "__main__":
    main()
