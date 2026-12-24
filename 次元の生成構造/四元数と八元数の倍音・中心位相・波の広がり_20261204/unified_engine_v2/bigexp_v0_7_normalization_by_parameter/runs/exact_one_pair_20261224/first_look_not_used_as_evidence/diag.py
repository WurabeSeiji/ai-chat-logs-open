import sys,importlib,numpy as np
sys.path.insert(0,'.')
X=importlib.import_module("exact_lib_one_pair_fixed_point_20261224");L=X.Lib(128);f=lambda M:np.array([[L.fl(v) for v in r] for r in M])
NN=f(L.NN)
def mats(p):
    t=L.trig(L.fix(p));V=f(L.dense(L.V,L.at(L.V,t,False)[0],X.NPAR));J=np.zeros((X.D,X.D));J[L.J["r"],L.J["c"]]=[L.fl(v) for v in L.at(L.J,t,False)[0]];return V,J@V
def lab(n):
    m=len(X.PAR);return "g%s"%(X.PAR[n],) if n<m else ("o%s"%(X.IU[n-m],) if n<m+len(X.IU) else ["phase","size"][n-m-len(X.IU)])
for th in [np.pi/6+d for d in(0,1e-3,1e-2,1e-1)]+[7*np.pi/6,11*np.pi/6,np.pi/2,np.pi/2+1e-2,np.pi/3,0.0,1e-2,1.0]:
    V,W=mats(th/4);ew,U=np.linalg.eigh(W.T@W+NN);ev=np.linalg.eigvalsh(V.T@V+NN)
    print(f"4phi={th:.4f} cos12phi={np.cos(3*th):+.4f} sin4phi={np.sin(th):+.4f} W:",np.round(ew[:5],9)," V:",np.round(ev[:4],9))
V,W=mats(np.pi/24);ew,U=np.linalg.eigh(W.T@W+NN)
for k in range(3):
    if ew[k]<1e-9: print(k,[(lab(n),round(U[n,k],3)) for n in np.flatnonzero(abs(U[:,k])>1e-3)], "|V a|",np.linalg.norm(V@U[:,k]))
