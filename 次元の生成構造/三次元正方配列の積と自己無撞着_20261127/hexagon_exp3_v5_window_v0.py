#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Hexagon 論文 実験 3：G2 3 形式 φ から八元数の積表 O8 への引き込みの窓（V5 の中、乱数なし）。

初期値：V5（G2 不変な 5 次元部分空間）の大円 x(θ) = cos θ · x_φ + sin θ · u 上の点
        x_φ = (0,0,0,0,1)（φ/|φ|）、u = (1, √7, √7, −√7, 0)/√22（(O8 − φ8)/|O8 − φ8|）
        速報 D・E の初期値 φ8/|φ8| + ε (O8 − φ8)/|O8 − φ8| は ε = tan θ にあたる。
写像：  V5 上の Tri（14 単項式、hexagon 論文 式 (21)。cmp_ops_c512_21_exact_v0.py で厳密に導出）、
        F(x) = Tri(x)/|Tri(x)|。
判定：  捕まった（captured）＝ O8 の周期 2 軌道 {x_O, F(x_O)} またはその像 {S x_O, S F(x_O)} の
        どれかに距離 0.02 以内（S は e0 の符号を 3 脚すべてで反転する GL(8)×O(8) の元で、
        V5 座標では (x0,x1,x2,x3,x4) → (−x0,−x1,−x2,−x3,x4)）。
        e000 ＝ (±1,0,0,0,0)（実単位だけの積表、階数 1 の固定点）に距離 1e-6 以内。
窓の端：θ の粗い走査で判定が切り替わる区間を見つけ、二分法で詰める。倍精度（float64）と
        mpmath 50 桁の両方で行い、両者が一致する桁までを誤差の幅とする。
φ のまわりの線形化：W = {x1 = x2 = −x3} の中の F（1 ステップ）の微分を sympy で厳密に求める。
"""
import sys

import mpmath as mp
import numpy as np
import sympy as sp

OUT = "results/hexagon_exp3_v5_window_v0.txt"
_lines = []


def log(s=""):
    print(s, flush=True)
    _lines.append(str(s))


def make_map(sqrt, arr):
    s7 = sqrt(7)

    def tri(x):
        x0, x1, x2, x3, x4 = x
        return arr([x0 ** 3 + x1 * x2 * x3 / s7,
                    x0 * x1 * x2 / s7 + x1 ** 2 * x3 / 7 + x1 * x4 ** 2 / 7,
                    x0 * x1 * x3 / s7 + x2 ** 3 / 7 - x2 * x4 ** 2 / 7,
                    x0 * x2 * x3 / s7 + x1 * x3 ** 2 / 7 + x3 * x4 ** 2 / 7,
                    -2 * x1 * x3 * x4 / 7 + x2 ** 2 * x4 / 7 + x4 ** 3 / 14])
    return tri


class Dyn:
    def __init__(self, prec):
        self.prec = prec
        if prec == "f64":
            self.sqrt, self.arr = np.sqrt, lambda v: np.array(v, dtype=float)
            self.norm = lambda v: float(np.linalg.norm(v))
            self.cos, self.sin, self.rad = np.cos, np.sin, np.radians
        else:
            mp.mp.dps = 50
            self.sqrt, self.arr = mp.sqrt, lambda v: list(v)
            self.norm = lambda v: mp.sqrt(sum(t * t for t in v))
            self.cos, self.sin, self.rad = mp.cos, mp.sin, mp.radians
        self.tri = make_map(self.sqrt, self.arr)
        s7, s42, s22 = self.sqrt(7), self.sqrt(42), self.sqrt(22)
        self.xphi = self.arr([0, 0, 0, 0, 1])
        self.u = self.arr([1 / s22, s7 / s22, s7 / s22, -s7 / s22, 0])
        xO = self.arr([1 / 8 + 0 * s7, s7 / 8, s7 / 8, -s7 / 8, s42 / 8])
        xOt = self.F(xO)
        S = lambda v: self.arr([-v[0], -v[1], -v[2], -v[3], v[4]])
        self.targets = [xO, xOt, S(xO), S(xOt)]
        self.e000 = self.arr([1, 0, 0, 0, 0])

    def F(self, x):
        y = self.tri(x)
        n = self.norm(y)
        return self.arr([t / n for t in y])

    def dist(self, a, b):
        return min(self.norm(self.arr([p - q for p, q in zip(a, b)])), self.norm(self.arr([p + q for p, q in zip(a, b)])))

    def start(self, deg):
        th = self.rad(deg)
        c, s = self.cos(th), self.sin(th)
        return self.arr([c * p + s * q for p, q in zip(self.xphi, self.u)])

    def classify(self, deg, nmax=200000):
        x = self.start(deg)
        for n in range(1, nmax + 1):
            x = self.F(x)
            if min(self.dist(x, t) for t in self.targets) < 0.02:
                return "captured", n
            if self.dist(x, self.e000) < 1e-6:
                return "e000", n
        return "undecided", nmax


def bisect(dyn, lo, hi, iters):
    clo, _ = dyn.classify(lo)
    chi, _ = dyn.classify(hi)
    assert clo != chi, (lo, hi, clo, chi)
    for _ in range(iters):
        mid = (lo + hi) / 2
        cm, _ = dyn.classify(mid)
        if cm == clo:
            lo = mid
        else:
            hi = mid
    return lo, hi, clo, chi


def main():
    log("Experiment 3: attraction window of the phi -> O8 flow inside V5 (no random numbers)")
    log("")
    # 1. φ のまわりの線形化（厳密）
    x = sp.symbols("x0:5")
    s7 = sp.sqrt(7)
    T = [x[0] ** 3 + x[1] * x[2] * x[3] / s7,
         x[0] * x[1] * x[2] / s7 + x[1] ** 2 * x[3] / 7 + x[1] * x[4] ** 2 / 7,
         x[0] * x[1] * x[3] / s7 + x[2] ** 3 / 7 - x[2] * x[4] ** 2 / 7,
         x[0] * x[2] * x[3] / s7 + x[1] * x[3] ** 2 / 7 + x[3] * x[4] ** 2 / 7,
         -sp.Rational(2, 7) * x[1] * x[3] * x[4] + x[2] ** 2 * x[4] / 7 + x[4] ** 3 / 14]
    J = sp.Matrix(T).jacobian(x).subs({x[0]: 0, x[1]: 0, x[2]: 0, x[3]: 0, x[4]: 1})
    lam = sp.Matrix(T).subs({x[0]: 0, x[1]: 0, x[2]: 0, x[3]: 0, x[4]: 1})
    log(f"1. Tri(x_phi) = {list(lam)}  (= x_phi/14)")
    Jt = (J / lam[4])  # 球面上の F の微分（動径方向を除く前）
    ev = Jt.eigenvals()
    log(f"   eigenvalues of DTri(x_phi)/(1/14) on R^5: {ev}  (the radial direction x_phi has 3 = cubic homogeneity)")
    log("   -> tangent multipliers of F at phi (excluding the radial 3): the remaining eigenvalues above")
    log("")
    # 2. 粗い走査（倍精度）
    d64 = Dyn("f64")
    log("2. coarse scan on the great circle (float64), theta in degrees, eps = tan(theta)")
    grid = list(range(-89, 90, 1))
    prev = None
    changes = []
    for deg in grid:
        if deg == 0:
            log("   theta =   0: phi itself (fixed point)")
            prev = None
            continue
        c, n = d64.classify(float(deg))
        if prev is not None and c != prev[1]:
            changes.append((prev[0], deg))
        prev = (deg, c)
        if deg % 5 == 0 or deg in (-1, 1):
            log(f"   theta = {deg:4d}  eps = {np.tan(np.radians(deg)):9.4g}  -> {c:9s} after {n} steps")
    log(f"   classification changes between: {changes}")
    log("")
    # 3. 窓の端：二分法（倍精度と 50 桁）
    log("3. window edges by bisection (float64: 40 halvings from the 1-degree bracket;")
    log("   mpmath 50 digits: 12 halvings starting from the float64 bracket widened to +-1e-6 degree)")
    dmp = Dyn("mp")
    for lo, hi in changes:
        a64 = bisect(d64, float(lo), float(hi), 40)
        mid = (a64[0] + a64[1]) / 2
        amp = bisect(dmp, mp.mpf(mid) - mp.mpf("1e-6"), mp.mpf(mid) + mp.mpf("1e-6"), 12)
        log(f"   edge in ({lo}, {hi}) deg: float64 theta in [{a64[0]:.14f}, {a64[1]:.14f}]  ({a64[2]} | {a64[3]})")
        log(f"                           mp50    theta in [{mp.nstr(amp[0], 15)}, {mp.nstr(amp[1], 15)}]  ({amp[2]} | {amp[3]})")
        log(f"                           eps = tan(theta) ~ {mp.nstr(mp.tan(mp.radians((amp[0] + amp[1]) / 2)), 12)}")
        lo_i, hi_i = max(mp.mpf(a64[0]), amp[0]), min(mp.mpf(a64[1]), amp[1])
        rel = "mp50 bracket contains float64 bracket" if (amp[0] <= a64[0] and a64[1] <= amp[1]) else (
            f"brackets overlap in [{mp.nstr(lo_i, 15)}, {mp.nstr(hi_i, 15)}]" if lo_i <= hi_i else "brackets DISJOINT")
        log(f"                           relation: {rel}")
    log("")
    # 4. 小さい ε（窓の最小値の確認）
    log("4. small eps (window minimum): float64 and mp50")
    for e in ["1e-4", "1e-8", "1e-12"]:
        deg64 = float(np.degrees(np.arctan(float(e))))
        degm = mp.degrees(mp.atan(mp.mpf(e)))
        c1, n1 = d64.classify(deg64)
        c2, n2 = dmp.classify(degm)
        c3, n3 = d64.classify(-deg64)
        log(f"   eps = +{e}: float64 {c1} after {n1} steps; mp50 {c2} after {n2} steps;  eps = -{e}: float64 {c3} after {n3}")
    with open(OUT, "w", encoding="utf-8") as f:
        f.write("\n".join(_lines) + "\n")


if __name__ == "__main__":
    sys.exit(main())
