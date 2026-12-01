#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Hexagon 論文 実験 4b：su(3) の構造定数結晶の引き込みの窓（Λ³ の中、乱数なし）。

初期値：大円 U(θ) = cos θ · f̂ + sin θ · v̂_R 上の点（f̂ = f/|f|、v̂_R = δ_A f/|δ_A f|、A は Sym²(su(3)) の
        既約成分 R に射影した対称行列。R = 27（カルタン二乗、乗数 1/3）と R = 8（d 記号、乗数 2）。
        A の種は決定論的な整数行列。射影はカシミール作用素の多項式。）
写像：  F(U) = Tri(U)/|Tri(U)|。Λ³（完全反対称テンソル）は Tri で厳密に不変なので、各ステップで Λ³ へ射影する
        （厳密な計算では何も変えない操作。浮動小数の丸めで生じる Λ³ の外の成分（そこでは不安定）を取り除く）。
判定：  K ステップ後に固定点（|F(U) ± U| < 1e-12）に着いたか、そのときの λ = <Tri U, U> で行き先を分類する。
        su(3) 結晶なら λ = −1/16、su(2) 結晶なら λ = −1/6（正規化した値）。
        行き先が切り替わる θ があれば、二分法で詰め、両端を mpmath 30 桁で計算し直して確かめる。
"""
import itertools
import sys

import mpmath as mp
import numpy as np

OUT = "results/hexagon_exp4b_su3_window_v0.txt"
_lines = []


def log(s=""):
    print(s, flush=True)
    _lines.append(str(s))


def su3_f():
    f = np.zeros((8, 8, 8))
    vals = {(0, 1, 2): 1.0, (0, 3, 6): 0.5, (0, 4, 5): -0.5, (1, 3, 5): 0.5, (1, 4, 6): 0.5, (2, 3, 4): 0.5,
            (2, 5, 6): -0.5, (3, 4, 7): np.sqrt(3) / 2, (5, 6, 7): np.sqrt(3) / 2}
    for (a, b, c), v in vals.items():
        for p in itertools.permutations(range(3)):
            sgn = np.linalg.det(np.eye(3)[list(p)])
            t = [(a, b, c)[k] for k in p]
            f[t[0], t[1], t[2]] = sgn * v
    return f


PERMS = [(p, np.linalg.det(np.eye(3)[list(p)])) for p in itertools.permutations(range(3))]


def antisym(T):
    return sum(sg * T.transpose(p) for p, sg in PERMS) / 6


def tri(T):
    return np.einsum("ipq,qjr,rpk->ijk", T, T, T, optimize=True)


def F(U):
    P = antisym(tri(U))
    return P / np.linalg.norm(P)


def direction(f, comp_c2, h=3.0):
    """Sym² の成分（正規化カシミール comp_c2）への射影 A と v = δ_A f。"""
    d = 8
    T = -f
    seed = np.array([[((i * 3 + j * 5 + i * j) % 7) - 3 for j in range(d)] for i in range(d)], dtype=float)
    A = seed + seed.T
    hun = np.einsum("abc,abc", f, f) / d
    vals = [0.0, 3.0, 8.0]

    def cas(X):
        return -sum(Tp @ (Tp @ X - X @ Tp) - (Tp @ X - X @ Tp) @ Tp for Tp in T)
    for c in vals:
        if c == comp_c2:
            continue
        A = (cas(A) - hun / h * c * A) / (hun / h * (comp_c2 - c))
    D = np.einsum("ia,ajk->ijk", A, f) + np.einsum("ja,iak->ijk", A, f) + np.einsum("ka,ija->ijk", A, f)
    return D / np.linalg.norm(D)


def start(fh, v, deg):
    th = np.radians(deg)
    return np.cos(th) * fh + np.sin(th) * v


def classify(U0, K=3000):
    U = U0 / np.linalg.norm(U0)
    for _ in range(K):
        U = F(U)
    TU = tri(U)
    lam = float(np.vdot(TU, U))
    res = min(np.linalg.norm(F(U) - U), np.linalg.norm(F(U) + U))
    if res >= 1e-12:
        return "undecided", lam, res
    for name, val in (("su3", -1 / 16), ("su2", -1 / 6)):
        if abs(lam - val) < 1e-10:
            return name, lam, res
    return f"other({lam:+.6f})", lam, res


def classify_mp(U0, K):
    mp.mp.dps = 30
    nz = [(i, j, k) for i, j, k in itertools.combinations(range(8), 3)]
    U = np.array(U0, dtype=object)
    U = np.vectorize(mp.mpf)(U.astype(float))
    n = mp.sqrt(sum(x * x for x in U.ravel()))
    U = U / n
    for _ in range(K):
        P = np.einsum("ipq,qjr,rpk->ijk", U, U, U, optimize=False) if False else None
        # 遅いが確実な縮約（Λ³ の独立成分だけを計算し、反対称に広げる）
        Pm = np.empty((8, 8, 8), dtype=object)
        Pm[...] = mp.mpf(0)
        for (i, j, k) in nz:
            s = mp.mpf(0)
            for p in range(8):
                for q in range(8):
                    if U[i, p, q] == 0:
                        continue
                    for r in range(8):
                        s += U[i, p, q] * U[q, j, r] * U[r, p, k]
            for perm, sg in PERMS:
                idx = tuple((i, j, k)[t] for t in perm)
                Pm[idx] = s * int(round(sg))
        n = mp.sqrt(sum(x * x for x in Pm.ravel()))
        U = Pm / n
    Uf = np.array(U.astype(float), dtype=float)
    TU = tri(Uf)
    lam = float(np.vdot(TU, Uf))
    for name, val in (("su3", -1 / 16), ("su2", -1 / 6)):
        if abs(lam - val) < 1e-6:
            return name, lam
    return "other", lam


def main():
    log("Experiment 4b: attraction window of the su(3) structure-constant crystal inside Lambda^3 (no random numbers)")
    log("")
    f = su3_f()
    fh = f / np.linalg.norm(f)
    lam_f = float(np.vdot(tri(fh), fh))
    log(f"normalized su(3) crystal: Tri(f^) = lambda f^ with lambda = {lam_f:.15f} (-1/16 = {-1/16})")
    for name, c2 in (("27 (Cartan square, multiplier 1/3)", 8.0), ("8 (d-symbol, multiplier 2)", 3.0)):
        v = direction(f, c2)
        log("")
        log(f"direction R = {name}:  <v, f^> = {float(np.vdot(v, fh)):.1e}")
        rows = []
        prev = None
        changes = []
        for deg in list(range(-89, 0, 1)) + list(range(1, 90, 1)):
            cl, lam, res = classify(start(fh, v, deg))
            rows.append((deg, cl, lam))
            if prev is not None and cl != prev[1] and deg - prev[0] == 1:
                changes.append((prev[0], deg, prev[1], cl))
            prev = (deg, cl)
        for deg, cl, lam in rows:
            if deg % 10 == 0 or deg in (-1, 1) or any(deg in (a, b) for a, b, *_ in changes):
                log(f"   theta = {deg:4d} deg (eps = tan = {np.tan(np.radians(deg)):9.4g}): {cl:9s} lambda = {lam:+.6f}")
        log(f"   changes between: {[(a, b, x, y) for a, b, x, y in changes]}")
        for a, b, x, y in changes:
            lo, hi = float(a), float(b)
            for _ in range(30):
                m = (lo + hi) / 2
                cl, _, _ = classify(start(fh, v, m))
                if cl == x:
                    lo = m
                else:
                    hi = m
            ca, la = classify_mp(start(fh, v, lo), 400)
            cb, lb = classify_mp(start(fh, v, hi), 400)
            log(f"   edge: theta in [{lo:.9f}, {hi:.9f}] deg (float64 bisection);"
                f" mp30 (400 steps): {lo:.9f} -> {ca} (lambda {la:+.6f}), {hi:.9f} -> {cb} (lambda {lb:+.6f})")
        # 小さい角度（窓の最小値）
        import collections
        log(f"   endpoints over the 178 starting angles: {dict(collections.Counter(cl for _, cl, _ in rows))}")
        ca, la = classify_mp(start(fh, v, 5.0), 300)
        log(f"   mp30 check at theta = 5 deg (300 steps): {ca} (lambda {la:+.6f})")
        for deg in (1e-3, 1e-6):
            for sg in (1, -1):
                cl, lam, res = classify(start(fh, v, sg * deg))
                log(f"   theta = {sg * deg:+g} deg: {cl} (lambda {lam:+.6f})")
        # 大円の平面 span{f^, v} から 1 ステップではみ出す量（非線形の項が作るのか、丸めなのかの区別）
        B = np.stack([fh.ravel(), v.ravel()])
        for deg in (1e-6, 1e-3, 1.0, 5.0, 20.0):
            U = start(fh, v, deg)
            W = F(U / np.linalg.norm(U)).ravel()
            r = W - (B @ W) @ B
            log(f"   out-of-plane part of F(U(theta)) after one step, theta = {deg:g} deg: {np.linalg.norm(r):.2e}"
                f"  (tan^2 theta = {np.tan(np.radians(deg)) ** 2:.2e}; float64 rounding ~ 1e-16)")
    with open(OUT, "w", encoding="utf-8") as fh_:
        fh_.write("\n".join(_lines) + "\n")


if __name__ == "__main__":
    sys.exit(main())
