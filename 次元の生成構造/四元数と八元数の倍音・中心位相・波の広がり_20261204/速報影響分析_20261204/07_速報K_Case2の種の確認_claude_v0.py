# 点検用の軽い確認（N=64, 各 220 歩 x 4 本）。Case 2 の解凍の種が何か、丸めの入り方を変えると行き先が変わるか。
import numpy as np, sys, time
D="/Users/kiharahanakira/GitHub/ai-chat-logs-open/次元の生成構造/三次元正方配列の積と自己無撞着_20261127/"
sys.path.insert(0,D)
from tri_loop_large_crystal_v0 import tri_prod_fast
c=np.load(D+"results/tri_loop_n64_tau10000_case2_control_states.npz")
U0=c["U_tau0"]; ref200=c["U_tau200"]
def outerA(V):
    V6=(V**2).reshape(8,8,8,8,8,8)
    return (V6.sum(axis=(1,2,3,4,5))+V6.sum(axis=(0,1,3,4,5))+V6.sum(axis=(0,1,2,3,5)))/3
def run(name,U,mode,n=220):
    t0=time.time(); prev=None; first=None; U=U.copy()
    for tau in range(1,n+1):
        P=tri_prod_fast(U); nrm=float(np.linalg.norm(P))
        if mode=="div": U=P/nrm
        elif mode=="mul": U=P*(1.0/nrm)
        elif mode=="pow2":
            import math
            k=math.frexp(float(np.abs(P).max()))[1]; U=np.ldexp(P,-k)   # 2 のべき乗で割る（向きは同じ、丸めなし）
        if prev is not None and first is None and abs(nrm-prev)>2e-3*(1 if mode!="pow2" else 1e9): first=tau
        prev=nrm
        if tau==200: U200=U/np.linalg.norm(U)
    Un=U/np.linalg.norm(U); nrmN=float(np.linalg.norm(tri_prod_fast(Un)))
    ov=abs(np.vdot(U200,ref200))
    print(f"{name}: first jump tau={first}, ||P||(normalized state, tau={n})={nrmN:.6f}, overlap with saved tau200={ov:.6f}, nz(>1e-5)={(np.abs(Un)>1e-5).sum()}, {time.time()-t0:.1f}s")
    print("   outer A energy @%d:"%n,np.round(outerA(Un),4))
run("A baseline (P/nrm)",U0,"div")
run("B rounding variant (P*(1/nrm))",U0,"mul")
run("C pow2 scaling (no norm division)",U0,"pow2")
Uc=U0.copy(); Uc[np.abs(Uc)<1e-12]=0.0
run("D dust(<1e-12) removed, P/nrm",Uc,"div")
