#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""解析：実数の 2×2×2 の配列で、Tri 1 回が「自分自身を一定の角だけ回したもの」になるものは、必ず 2 歩で元に戻る。2026-12-22
走行はしない。乱数は使わない（数値確認の出発点は √素数 の倍数の小数部分）。

問い: Tri(T) = λ (g, h, g) T （λ > 0、g・h は 2×2 の直交行列。g は 1・3 番目、h は 2 番目の添字に働く）。
  Tri は T → (g, h, g) T と交換するので、この T は毎歩同じ回転を受け続ける。(g², h², g²) T ≠ T の解があれば、向きのある回転になる。
  1・3 番目が違う回転のときは Tri と交換しないので、同じ回転が続く形にならない（この解析の対象外）。
結論: λ ≠ 0 の解は全部 (g², h², g²) T = T。
記号: 添字を e1 ± i e2 で読む。A = T+++、B = T++-、C = T+-+、D = T-++（残りは共役）。S = B + D、s = B + D、d = B − D、Q = B² + D²、m = |s|²、n = |d|²。
  TriA = A(|S|²+2|C|²) + CQ、 TriC = C(|S|²+2|A|²) + AQ*、 TriB = (|A|²+|C|²)S + 2D*(AC*+B²)、 TriD = (|A|²+|C|²)S + 2B*(AC*+D²)   … [0]
場合 I（g・h とも回転）: 右辺は zA A、zB B、zC C、zB D で、|zA| = |zB| = |zC|、zA zC* = zB²。2 歩で戻らないなら Im のどれかが 0 でない。
  A = 0 または C = 0 なら（両方 0 でなければ）Q = 0、よって s² = −d²、zB も実。A = C = 0 のとき：実部と虚部を比べて zB は実。s = d = 0 なら zA、zC は実。
  A, C ≠ 0：A, C > 0、AC = 1 にそろえる。ζ = 2 + (s²+d²)/2、g = A²、h = C² として zA = m + hζ、zC = m + gζ*。|zA| = |zC| から g = h = 1、または 2m Re ζ = −(g+h)|ζ|²。
  m, n ≠ 0：[I-1±] 基底が 1。[I-2] 基底に q² + 2 が入り、q = Im d² が実数にならない。
  m = 0：[I-s0] 基底が 1。 n = 0：g = h = 1 のとき m = 4、x = Re s² = −12 で |x| ≤ m に反する。もう一方は Re ζ < 0 から m > 4、X = Re zB > 0 なのに (g+h)m + 2Re ζ = −8X/m < 0 が要り、左辺は m + 4 以上なので反する。
場合 III（g 回転、h 鏡映）: A ≠ 0（C ≠ 0 も同じ）：[III] 基底が 1。A = 0、C ≠ 0：TriC = 0 から S = 0、z = 2B² = λ で実。A = C = 0：g は T を変えない。
場合 II（g 鏡映、h 角 β の回転）: TriA = zC*、TriC = z*A*、TriB = zD、TriD = zB、z = λe^{iβ}。sin β ≠ 0 とする。h の方向の不変性から |B|²+|D|²+2Re(AC) = 0 … [K]。
  A = 0 または C = 0 なら [K] から B = D = 0、すると z = 0。以下 A, C ≠ 0、κ = AC = −k + ie（k = (m+n)/4）、c = |C|、σ = C²s²/c²、τ = C²d²/c²、w = (σ+τ)/2。
  (1) z = κ(2+m/c²) + w、 (2) κz = c²m + 2|κ|² + κ*w、 (3) mz = m(2(a²+c²)+m/2−n) + 2κσ* + σ*τ/2、 (4) −nz = n(m−n/2) − 2κτ* − στ*/2。
  e ≠ 0：Re w = k(2+m/c²) と |w| ≤ 2k から m = 0（または k = 0）、w = 2k、すると e = 0 で矛盾。
  e = 0：m = 0 なら (1)(4) から τ = n（実）、z は実で矛盾。m > 0 なら a = c。k = 1 にそろえると σ*τ = mτ + mσ + 4σ* − 4m − 5m²、|τ| = 4 − m から [II] cos θ = 3 または (m+2)/2 > 1 で矛盾。
場合 IV（両方鏡映）: g² = h² = 1 なので 2 歩で戻る。
出力: results/<このファイル名>.txt
"""
import pathlib
import numpy as np
import sympy as sp
from scipy.optimize import least_squares

OUT = pathlib.Path(__file__).resolve().parent / "results" / (pathlib.Path(__file__).stem + ".txt")
LOG = []


def say(*a):
    LOG.append(" ".join(str(x) for x in a)); print(LOG[-1], flush=True)


A, B, C, D, Ac, Bc, Cc, Dc = sp.symbols("A B C D Ac Bc Cc Dc")
R = range(2)


def tris(A, B, C, D, Ac, Bc, Cc, Dc):
    S, Sc = B + D, Bc + Dc
    return (A * (S * Sc + 2 * C * Cc) + C * (B**2 + D**2), (A * Ac + C * Cc) * S + 2 * Dc * (A * Cc + B**2),
            C * (S * Sc + 2 * A * Ac) + A * (Bc**2 + Dc**2), (A * Ac + C * Cc) * S + 2 * Bc * (A * Cc + D**2))


def basis(name, E, vs):
    g = sp.groebner([e for e in E if e != 0], *vs, order="grevlex")
    say(f"   [{name}] Groebner basis: {len(g.exprs)} element(s): {[str(e) for e in g.exprs[:3]]}")
    return g


def formulas():
    T = {(0, 0, 0): A, (0, 0, 1): B, (0, 1, 0): C, (1, 0, 0): D, (1, 1, 1): Ac, (1, 1, 0): Bc, (1, 0, 1): Cc, (0, 1, 1): Dc}
    tri = lambda a, b, c: sum(T[a, p, q] * T[1 - q, b, r] * T[1 - r, 1 - p, c] for p in R for q in R for r in R)
    f = tris(A, B, C, D, Ac, Bc, Cc, Dc)
    say("[0] formulas for Tri in the variables A, B, C, D agree with the definition:", all(sp.expand(tri(*i) - e) == 0 for i, e in zip([(0, 0, 0), (0, 0, 1), (0, 1, 0), (1, 0, 0)], f)))
    s, d, sc, dc = sp.symbols("s d sc dc")
    v = {B: (s + d) / 2, D: (s - d) / 2, Bc: (sc + dc) / 2, Dc: (sc - dc) / 2}
    b, e = (sp.expand(x.subs(v)) for x in (f[1], f[3]))
    P = A * Cc
    ok1 = sp.expand(b + e - (s * (2 * (A * Ac + C * Cc) + s * sc / 2 - d * dc) + sc * (2 * P + d**2 / 2))) == 0
    ok2 = sp.expand(b - e - (d * (s * sc - d * dc / 2) - dc * (2 * P + s**2 / 2))) == 0
    say("[0] TriB + TriD and TriB - TriD in s, d:", ok1, ok2)


def case1():
    m, n, x, y, p, q, G, X, Y, t, g, h = sp.symbols("m n x y p q G X Y t g h")
    v, w = 2 + (x + y) / 2, (p + q) / 2
    E = [x**2 + p**2 - m**2, y**2 + q**2 - n**2, m * Y + 2 * p - (x * q - y * p) / 2, n * Y - 2 * q - (x * q - y * p) / 2,
         m * X - (m * (2 * G + m / 2 - n) + 2 * x + (x * y + p * q) / 2), n * X - (n * (m - n / 2) - 2 * y - (x * y + p * q) / 2)]
    say("case I (g, h rotations), Y = Im zB not 0:")
    for sg in (1, -1):
        r = basis(f"I-1{'+' if sg > 0 else '-'}", [sp.expand(e.subs({G: 2}).subs(X, sg * (v + m)).subs(Y, sg * w)) for e in E] + [Y - sg * w, t * Y * m * n - 1], [t, Y, x, y, p, q, m, n])
        assert r.exprs == [1]
    prod = [m**2 + G * m * v + v**2 - w**2 - (X**2 - Y**2), G * m * w + 2 * v * w - 2 * X * Y]
    r = basis("I-2", E + [2 * m * v + G * (v**2 + w**2)] + prod + [t * Y * m * n - 1], [t, X, Y, x, y, p, q, m, n, G])
    ok = r.contains(q**2 + 2)
    say("   [I-2] q^2 + 2 is in the ideal (no real q):", ok); assert ok
    v, w, G2 = 2 + y / 2, q / 2, g + h
    r = basis("I-s0", [g * h - 1, y**2 + q**2 - n**2, n * Y - 2 * q, n * X - (-n**2 / 2 - 2 * y), (h * v)**2 + (h * w)**2 - (g * v)**2 - (g * w)**2,
                       v**2 - w**2 - (X**2 - Y**2), 2 * v * w - 2 * X * Y, t * w * n - 1], [t, X, Y, y, q, n, g, h])
    assert r.exprs == [1]


def case3():
    z, zc, l, t = sp.symbols("z zc l t")
    cj = lambda e: e.subs({B: Bc, Bc: B, C: Cc, Cc: C, D: Dc, Dc: D, z: zc, zc: z}, simultaneous=True)
    a, b, c, d = tris(sp.Integer(1), B, C, D, sp.Integer(1), Bc, Cc, Dc)
    E = [sp.expand(e) for e in (a - z * C, b - l * Dc, c - z, d - l * Bc)]
    E += [sp.expand(cj(e)) for e in E] + [z * zc - l**2, t * (z - zc) * l - 1]
    say("case III (g rotation, h reflection), A = 1, Im z not 0:")
    assert basis("III", E, [t, z, zc, l, B, Bc, D, Dc, C, Cc]).exprs == [1]


def case2():
    m, c = sp.symbols("m c")
    S2 = 1 - c**2
    rhs = ((m + 4) * c - (4 + 5 * m))**2 + (m - 4)**2 * S2
    f = sp.factor(2 * (1 - c) * (4 - m)**2 - rhs)
    say("case II (g reflection, h rotation), last step: |(sigma* - m) tau|^2 - |m sigma + 4 sigma* - 4m - 5m^2|^2, divided by m^2 =", f, " roots in cos(theta):", sp.solve(f, c))


def numeric(starts=1500):
    tri = lambda T: np.einsum("ipq,qjr,rpk->ijk", T, T, T)
    rot = lambda t: np.array([[np.cos(t), -np.sin(t)], [np.sin(t), np.cos(t)]])
    act = lambda g, h, T: np.einsum("ia,jb,kc,abc->ijk", g, h, g, T)
    F, I = np.diag([1., -1.]), np.eye(2)
    prim = np.sqrt([2, 3, 5, 7, 11, 13, 17, 19, 23, 29])
    say(f"numerical check: least squares from {starts} fixed starting points per case, |T| = 1, solutions with lambda > 1e-3")
    for nm, f, e in (("I", I, I), ("II", F, I), ("III", I, F)):
        G = lambda a, b: (rot(a) @ f, rot(b) @ e)
        def res(x):
            T = x[:8].reshape(2, 2, 2)
            return np.append((tri(T) - x[10] * act(*G(x[8], x[9]), T)).ravel(), (T**2).sum() - 1)
        c1, c2 = [], []
        for n in range(1, starts + 1):
            k = (n * prim) % 1
            T = np.cos(2 * np.pi * k[:8]); T /= np.linalg.norm(T)
            r = least_squares(res, np.concatenate([T, 2 * np.pi * k[8:], [np.linalg.norm(tri(T.reshape(2, 2, 2)))]]), xtol=1e-15, ftol=1e-15, gtol=1e-15, max_nfev=300)
            if r.cost > 1e-26 or abs(r.x[10]) < 1e-3:
                continue
            T = r.x[:8].reshape(2, 2, 2); g, h = G(r.x[8], r.x[9])
            c1.append(np.degrees(np.arccos(np.clip((T * act(g, h, T)).sum(), -1, 1)))); c2.append(np.linalg.norm(act(g @ g, h @ h, T) - T))
        c1 = np.array(c1)
        say(f"   case {nm}: {len(c1)} solutions;  largest |(g^2,h^2,g^2)T - T| = {max(c2):.2e};  angle between T and (g,h,g)T: within 0.01 deg of 0 or 180: {int(((c1 < .01) | (c1 > 179.99)).sum())}, others: {int(((c1 >= .01) & (c1 <= 179.99)).sum())} (range {c1.min():.2f}..{c1.max():.2f} deg)")


if __name__ == "__main__":
    formulas(); case1(); case2(); case3(); numeric()
    OUT.write_text("\n".join(LOG) + "\n", encoding="utf-8")
