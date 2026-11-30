#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
E_8 結晶まわりの接空間固有値 14/15・7/5 の解析的導出（m·m·m ブロックを持たない分解）

ブロック閉包の係数を群論の量だけで書き、sympy でヤコビアンの固有値を厳密に求める。
  h_i  : 単純因子 H_i の双対コクセター数（E_8 の長ルート規格化、h(E_8)=30）
  C_i  : 余空間 m 上での H_i の 2 次カシミール（同じ規格化）
  E_8 結晶では Tri(f) = 15 f（このブロック閉包の符号規約）

(A) 単純部分群・2 ブロック（hhh, hmm）：
    Tri_0 = (h/2) w0^3 + (15 - h/2) w1^3
    Tri_1 = (h/2) w0 w1^2 + (15 - h/2) w1^3
(B) 2 因子の積・4 ブロック（H1H1H1, H1mm, H2H2H2, H2mm）：
    Tri_x1 = (h1/2) x1^3 + (15 - h1/2) y1^3
    Tri_y1 = (h1/2) x1 y1^2 + (C1 - h1/2) y1^3 + C2 y1 y2^2
    Tri_x2 = (h2/2) x2^3 + (15 - h2/2) y2^3
    Tri_y2 = (h2/2) x2 y2^2 + (C2 - h2/2) y2^3 + C1 y2 y1^2
乱数なし。
"""
import sympy as sp

lam = sp.symbols("lam")


def spectrum(F, vars_):
    J = sp.Matrix(F).jacobian(vars_).subs({v: 1 for v in vars_})
    rows = [sp.nsimplify(sum(J.row(i))) for i in range(J.shape[0])]
    ev = sorted([sp.nsimplify(e / 15) for e, m in J.eigenvals().items() for _ in range(m)], reverse=True)
    return J, rows, ev


print("=" * 80)
print("(A) Simple subgroup, 2 blocks: E_8 ⊃ SO(16)")
w0, w1, h = sp.symbols("w0 w1 h", positive=True)
FA = [h / 2 * w0**3 + (15 - h / 2) * w1**3,
      h / 2 * w0 * w1**2 + (15 - h / 2) * w1**3]
JA = sp.Matrix(FA).jacobian([w0, w1]).subs({w0: 1, w1: 1})
print("  general char. poly:", sp.factor((JA - lam * sp.eye(2)).det()))
print("  => tangent eigenvalue mu = h / 15 = 2 h(H) / h(E_8)")
J, rows, ev = spectrum([f.subs(h, 14) for f in FA], [w0, w1])
print("  SO(16): h=14, polynomials:", [sp.expand(f.subs(h, 14)) for f in FA])
print("  row sums (must be 45 = 3*15):", rows, " eigenvalues/15:", ev)

print("=" * 80)
print("(B) Two-factor product, 4 blocks, no m·m·m: E_8 ⊃ E_7 × SU(2)")
x1, y1, x2, y2 = sp.symbols("x1 y1 x2 y2")
h1, h2, C1, C2 = sp.symbols("h1 h2 C1 C2", positive=True)
FB = [h1 / 2 * x1**3 + (15 - h1 / 2) * y1**3,
      h1 / 2 * x1 * y1**2 + (C1 - h1 / 2) * y1**3 + C2 * y1 * y2**2,
      h2 / 2 * x2**3 + (15 - h2 / 2) * y2**3,
      h2 / 2 * x2 * y2**2 + (C2 - h2 / 2) * y2**3 + C1 * y2 * y1**2]
JB = sp.Matrix(FB).jacobian([x1, y1, x2, y2]).subs({x1: 1, y1: 1, x2: 1, y2: 1})
print("  general char. poly (C1 + C2 = 15):",
      sp.factor((JB.subs(C2, 15 - C1) - lam * sp.eye(4)).det()))
vals = {h1: 18, h2: 2, C1: sp.Rational(57, 4), C2: sp.Rational(3, 4)}
J, rows, ev = spectrum([f.subs(vals) for f in FB], [x1, y1, x2, y2])
print("  E7xSU(2): h1=18, h2=2, C_E7(56)=57/4, C_SU2(2)=3/4")
print("  char. poly:", sp.factor((J - lam * sp.eye(4)).det()))
print("  row sums (must be 45):", rows, " eigenvalues/15:", ev)
