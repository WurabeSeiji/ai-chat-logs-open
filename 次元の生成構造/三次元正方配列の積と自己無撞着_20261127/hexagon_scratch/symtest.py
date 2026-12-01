import numpy as np, sys, mpmath as mp
sys.path.insert(0,'.')
from hexagon_exp2_o8_defect_window_v0 import Dyn, O_INT, Sparse64
d64=Dyn(np.float64); s64=Sparse64('f64'); smp=Sparse64('mp')
c=(1,2,3); s=int(O_INT[c])
def series(sp_, x, Ks):
    out=[]; n=0
    for K in Ks:
        while n<K: x=sp_.F(x); n+=1
        out.append((K, d64.orbit_residual(sp_.full(x))))
    return out
# (a) float64, small eps, long run
for eps in (1e-3,1e-1):
    x=s64.start(c,s,eps)
    print('f64 eps',eps,[f'{K}:{r:.3e}' for K,r in series(s64,x,(20000,40000,80000,160000,320000))],flush=True)
# (b) mp, eps=0.1, with and without symmetry-breaking eta on all 64 cells
for eta in (0,'1e-20','1e-12'):
    x=smp.start(c,s,0.1)
    if eta:
        x=[v+mp.mpf(eta)*mp.sin(n+1) for n,v in enumerate(x)]
        nr=mp.sqrt(sum(v*v for v in x)); x=[v/nr for v in x]
    print('mp40 eps 0.1 eta',eta,[f'{K}:{r:.3e}' for K,r in series(smp,x,(10000,20000,40000,80000))],flush=True)
