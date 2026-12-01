import numpy as np, sys
sys.path.insert(0,'.')
from cmp_ops_common_v0 import cd_table, op_einsum, proj_dist
op=op_einsum("izx,yjx,yzk->ijk")
O=cd_table(8); U0=O/np.linalg.norm(O)
for pos in [(0,0,0),(0,1,1),(1,2,3),(1,2,4),(7,7,7),(3,0,5)]:
    U=U0.copy(); U[pos]+=1e-4; U/=np.linalg.norm(U)
    out=[]
    for n in range(1,20001):
        P=op(U); U=P/np.linalg.norm(P)
        if n in (150,1000,5000,20000):
            P=op(U); r=proj_dist(op(P/np.linalg.norm(P)),U)
            out.append(f"n={n}: d={proj_dist(U,U0):.4e} per={r:.1e}")
    print(pos, ' | '.join(out))
