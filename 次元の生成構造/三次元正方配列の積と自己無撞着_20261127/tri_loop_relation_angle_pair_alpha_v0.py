# -*- coding: utf-8 -*-
"""関係どうしの角度による読出し v0 の補助：同じ外側サイトの 2 状態へ向かう関係の細い角度 α を、更新の回数ごとに追う（τ は回数の添字のみ）。"""
import sys,numpy as np
sys.path.insert(0,'.')
from tri_loop_relation_angle_readout_v0 import *
O8=np.array(make_mult_table(8),float); H,M8,_=build_H_and_M8(O8)
D0=np.zeros((8,8,8));D0[0,0,0]=1
Q4=np.zeros((8,8,8))
for a in range(4):
  for b in range(4): Q4[a,b,:4]=O8[a,b,:4]
cases={'vac':H,'P4':H+0.16*make_probe_from_outer(D0,M8),'PH4':H+0.16*make_probe_from_outer(Q4,M8)}
out={}
for nm,U in cases.items():
  U=U/np.linalg.norm(U); al=[]
  for t in range(81):
    V=U.transpose(0,2,1); n=np.linalg.norm(V,axis=2)
    st=[i for i in range(64) if n[i].max()>1e-10*n.max()]
    # per vertex i: small angle between v_ik and v_il for the near-parallel pair
    per=[]
    for i in st:
      ks=[k for k in st if n[i,k]>1e-10*n.max()]
      Vu=V[i,ks]/n[i,ks][:,None]; G=np.abs(Vu@Vu.T); np.fill_diagonal(G,0)
      per.append(np.arccos(min(1,G.max())))
    al.append((np.mean(per),np.max(per)-np.min(per)))
    U,_=step(U)
  out[nm]=np.array(al)
for t in list(range(0,12))+list(range(12,81,4)):
  print(t, '  '.join(f"{nm}: {out[nm][t,0]:.6f} (site spread {out[nm][t,1]:.1e})" for nm in out))
