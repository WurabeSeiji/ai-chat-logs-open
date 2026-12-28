#!/usr/bin/env python3
"""7/18 の論文（反復交換散乱における有限位数共鳴）の対応 N(R) = 4*pi/(1-R)^2, R_{n,m} = cos^2(pi*m/n) について、
観測値 137.035999177 と 128.946 の近くに、位数 n がいくつ以下の根がどれだけあるかを数える。
走行ではなく算術の確認。乱数は使わない。mpmath 50 桁。
出力: results/density_of_finite_order_roots_near_alpha_inverse_v1_20261228.txt
"""
import os
from math import gcd
from mpmath import mp, mpf, pi, sin
mp.dps = 50
here = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
out = []
def N(n, m):
    return 4*pi/(sin(pi*mpf(m)/n)**4)      # 1 - cos^2 = sin^2
out.append('named roots of the paper:')
for n, m in [(124, 23), (122, 23), (620, 117), (567, 107)]:
    out.append(f'  N(R_{{{n},{m}}}) = {mp.nstr(N(n,m), 18)}')
targets = [('alpha^-1(0)', mpf('137.035999177')), ('alpha^-1(MZ)', mpf('128.946'))]
for name, T in targets:
    out.append(f'\ntarget {name} = {T}')
    for nmax in [50, 124, 200, 620, 1000]:
        best = None; cnt1 = cnt01 = cnt001 = 0
        for n in range(3, nmax+1):
            for m in range(1, n):
                if gcd(m, n) != 1: continue
                if 2*m >= n: continue            # 0 < pi*m/n < pi/2
                d = abs(N(n, m) - T)
                if d < 1: cnt1 += 1
                if d < mpf('0.1'): cnt01 += 1
                if d < mpf('0.01'): cnt001 += 1
                if best is None or d < best[0]: best = (d, n, m)
        out.append(f'  n <= {nmax:4d}: roots within 1: {cnt1:5d}, within 0.1: {cnt01:4d}, within 0.01: {cnt001:3d}; closest R_{{{best[1]},{best[2]}}}, |N - target| = {mp.nstr(best[0], 6)}')
txt = '\n'.join(out) + '\n'
open(os.path.join(here, 'results', 'density_of_finite_order_roots_near_alpha_inverse_v1_20261228.txt'), 'w').write(txt)
print(txt)
