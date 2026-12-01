#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Hexagon 論文 実験 8：シードの谷の深さ（鞍型の特異点の近くでの滞在時間とシードの大きさ）。乱数なし。

ねらい：豊かな対称性をもつ構造（八元数の積表 O8、G2 3 形式 φ、su(3) の結晶）は、ごく小さなシード（1 マスなど）から
出発したときにだけ、その近くに長くとどまる形で現れる。ここで測るのは「どこまで小さなシードでも、その構造の近くに
とどまるか」と「とどまる時間がシードの大きさでどう伸びるか」である。鞍点の線形化の不安定な乗数を ρ とすると、
滞在時間は n(ε) ≈ log(C/ε)/log ρ と予想される（予想であって、ここでは測った数と比べる）。

(a) O8 の値が 0 のマス (0,1,0) に大きさ ε のシード（ε = 10^-2 … 10^-40）。mpmath 60 桁で全 512 成分の Tri を反復し、
    軌道からのずれ r(U_n) が 0.5 を超える最初のステップ n_d を記録する。
(b) O8 の値が 0 でないマス (1,2,3)（rel +1）と (0,0,0)（rel +1）に ε のシード（ε = 10^-4 … 10^-30）。mpmath 60 桁の
    64 成分の写像で 2000 ステップ回し、周期 2 軌道の 2 点 x_O, F(x_O) への 60 桁の距離 d(U_n) と、倍精度の軌道からのずれ
    r(U_n)（1e-16 より小さい値は分解できない）を記録する。
(c) V5 の大円 x(θ) = cos θ x_φ + sin θ u、ε = tan θ = 10^-1 … 10^-40（mpmath 60 桁）：
    φ から距離 0.1 を離れる最初のステップ n_φ と、O8 の周期 2 軌道（または Σ0 像）に距離 0.02 で捕まるステップ n_O。
(d) su(3) の結晶 f̂ と d 記号の向き R = 8（乗数 2）の大円、θ = 10^-k 度（k = 0 … 12）、mpmath 40 桁（Λ³ の独立成分で計算）：
    λ(n) = <Tri U, U> が su(3) の値 −1/16 から 0.01 以上ずれる最初のステップ n_s と、|λ + 1/6| < 1e-6 となる最初のステップ。
"""
import itertools
import sys
import time

import mpmath as mp
import numpy as np

import hexagon_exp2_o8_defect_window_v0 as e2
import hexagon_exp4b_su3_window_v0 as e4b
from hexagon_exp1_composition_tables_exact_v0 import table

OUT = "results/hexagon_exp8_seed_depth_saddles_v0.txt"
_lines = []


def log(s=""):
    print(s, flush=True)
    _lines.append(str(s))


mp.mp.dps = 60
O_INT = np.array(table(8))
D64 = e2.Dyn(np.float64)


def mp_tri_full(U):
    """U: 8x8x8 の mpf のリスト（入れ子）。Tri(U)_ijk = Σ_p (M_p M_j M_p)_ik、M_j = U[:, j, :]。"""
    M = [mp.matrix([[U[i][j][k] for k in range(8)] for i in range(8)]) for j in range(8)]
    out = [[[mp.mpf(0)] * 8 for _ in range(8)] for _ in range(8)]
    for j in range(8):
        S = mp.zeros(8, 8)
        for p in range(8):
            S += M[p] * M[j] * M[p]
        for i in range(8):
            for k in range(8):
                out[i][j][k] = S[i, k]
    return out


def mp_norm(U):
    return mp.sqrt(sum(v * v for a in U for b in a for v in b))


def to_np(U):
    return np.array([[[float(v) for v in b] for b in a] for a in U])


def part_a():
    log("(a) O8 + zero-cell seed at (0,1,0): first step n_d with orbit residual r > 0.5 (mpmath 60 digits, full map)")
    cell = (0, 1, 0)
    rows = []
    for k in (2, 4, 8, 12, 16, 20, 30, 40):
        eps = mp.mpf(10) ** (-k)
        U = [[[mp.mpf(int(O_INT[i, j, l])) / 8 for l in range(8)] for j in range(8)] for i in range(8)]
        U[cell[0]][cell[1]][cell[2]] += eps
        n = mp_norm(U)
        U = [[[v / n for v in b] for b in a] for a in U]
        nd = None
        for step in range(1, 400):
            P = mp_tri_full(U)
            n = mp_norm(P)
            U = [[[v / n for v in b] for b in a] for a in P]
            if D64.orbit_residual(to_np(U)) > 0.5:
                nd = step
                break
        rows.append((k, nd))
        log(f"   eps = 1e-{k:<3d}: n_d = {nd}")
    ks = np.array([k for k, nd in rows if nd is not None], float)
    nds = np.array([nd for k, nd in rows if nd is not None], float)
    slope = np.polyfit(ks, nds, 1)[0]
    log(f"   fitted n_d = a + b * log10(1/eps): b = {slope:.4f} steps per decade  ->  growth per step 10^(1/b) = {10 ** (1 / slope):.5f}"
        f"  (compare sqrt(25/9) = 5/3 = 1.66667)")


def part_b():
    log("(b) O8 + non-zero-cell seed, 64-component map, mpmath 60 digits, 2000 steps: orbit residual r(U_n)")
    sp = e2.Sparse64("mp")
    mp.mp.dps = 60
    log("   d(U_n) = distance (60 digits) from U_n to the nearer of the two points x_O, F(x_O) of the period-2 orbit of O8;")
    log("   r(U_n) = orbit residual (double precision; it cannot resolve values below about 1e-16)")
    x0 = [v for v in sp.x0]
    nr = mp.sqrt(sum(v * v for v in x0))
    x0 = [v / nr for v in x0]
    x1 = sp.F(x0)

    def dist(x):
        return min(mp.sqrt(sum((a - b) ** 2 for a, b in zip(x, y))) for y in (x0, x1))
    for cell, name in (((1, 2, 3), "abc (1,2,3)"), ((0, 0, 0), "000 (0,0,0)")):
        s = int(O_INT[cell])
        for k in (4, 8, 12, 20, 30):
            x = sp.start(cell, s, mp.mpf(10) ** (-k))
            out = []
            for n in range(1, 2001):
                x = sp.F(x)
                if n in (1, 10, 100, 1000, 2000):
                    out.append(f"n={n}: d={mp.nstr(dist(x), 4)}, r={D64.orbit_residual(sp.full(x)):.2e}")
            log(f"   {name}, rel +1, eps = 1e-{k}: " + "; ".join(out))


def part_c():
    log("(c) V5 great circle from phi toward O8, eps = tan(theta), mpmath 60 digits")
    import hexagon_exp3_v5_window_v0 as e3
    d = e3.Dyn("mp")
    mp.mp.dps = 60
    xphi = d.xphi
    fit = []
    for k in (1, 2, 4, 8, 12, 16, 20, 30, 40):
        eps = mp.mpf(10) ** (-k)
        th = mp.atan(eps)
        x = d.arr([mp.cos(th) * p + mp.sin(th) * q for p, q in zip(d.xphi, d.u)])
        n_phi = n_O = None
        for n in range(1, 2000):
            x = d.F(x)
            if n_phi is None and d.dist(x, xphi) > mp.mpf("0.1"):
                n_phi = n
            if min(d.dist(x, t) for t in d.targets) < mp.mpf("0.02"):
                n_O = n
                break
        log(f"   eps = 1e-{k:<3d}: leaves the 0.1-ball around phi at n = {n_phi}; captured by the O8 orbit at n = {n_O}")
        fit.append((k, n_phi))
    b = np.polyfit([a for a, _ in fit], [c for _, c in fit], 1)[0]
    log(f"   fitted steps per decade of 1/eps (n_phi): {b:.4f}; predicted 1/log10(2) = {1 / np.log10(2):.4f} (largest multiplier of phi in V5 is 2)")


def part_d():
    log("(d) su(3) crystal, direction R = 8 (multiplier 2), theta = 10^-k degrees, mpmath 40 digits (Lambda^3 components)")
    mp.mp.dps = 40
    f = e4b.su3_f()
    fh = f / np.linalg.norm(f)
    v = e4b.direction(f, 3.0)
    trip = list(itertools.combinations(range(8), 3))
    perms = [(p, round(np.linalg.det(np.eye(3)[list(p)]))) for p in itertools.permutations(range(3))]

    def expand(c):
        U = [[[mp.mpf(0)] * 8 for _ in range(8)] for _ in range(8)]
        for (a, b, cc), val in zip(trip, c):
            for p, sg in perms:
                idx = tuple((a, b, cc)[q] for q in p)
                U[idx[0]][idx[1]][idx[2]] = val * sg
        return U

    def tri8(U):
        M = [mp.matrix([[U[i][j][k] for k in range(8)] for i in range(8)]) for j in range(8)]
        out = []
        for (a, b, c) in trip:
            S = mp.mpf(0)
            for p in range(8):
                S += (M[p] * M[b] * M[p])[a, c]
            out.append(S)
        return out

    def lam(c):
        U = expand(c)
        T = tri8(U)
        return 6 * sum(x * y for x, y in zip(T, c)) / (6 * sum(x * x for x in c))
    fit = []
    for k in (0, 2, 4, 6, 8, 10, 12):
        th = mp.radians(mp.mpf(10) ** (-k))
        c = [mp.cos(th) * mp.mpf(fh[t]) + mp.sin(th) * mp.mpf(v[t]) for t in trip]
        nr = mp.sqrt(6 * sum(x * x for x in c))
        c = [x / nr for x in c]
        n_s = n_2 = None
        for n in range(1, 400):
            T = tri8(expand(c))
            nr = mp.sqrt(6 * sum(x * x for x in T))
            c = [x / nr for x in T]
            l = lam(c)
            if n_s is None and abs(l + mp.mpf(1) / 16) > mp.mpf("0.01"):
                n_s = n
            if abs(l + mp.mpf(1) / 6) < mp.mpf("1e-6"):
                n_2 = n
                break
        log(f"   theta = 1e-{k:<2d} deg: lambda leaves -1/16 by 0.01 at n = {n_s}; reaches -1/6 (su(2)) at n = {n_2}")
        fit.append((k, n_s))
    b = np.polyfit([a for a, _ in fit], [c for _, c in fit], 1)[0]
    log(f"   fitted steps per decade of 1/theta (n_s): {b:.4f}; predicted 1/log10(2) = {1 / np.log10(2):.4f} (multiplier of the d-symbol direction is 2)")


def main():
    t0 = time.time()
    log("Experiment 8: depth of the seed valley at saddle-type structures (no random numbers)")
    log("")
    part_c()
    log("")
    part_b()
    log("")
    part_d()
    log("")
    part_a()
    log("")
    log(f"elapsed {time.time() - t0:.0f} s")
    with open(OUT, "w", encoding="utf-8") as fh:
        fh.write("\n".join(_lines) + "\n")


if __name__ == "__main__":
    sys.exit(main())
