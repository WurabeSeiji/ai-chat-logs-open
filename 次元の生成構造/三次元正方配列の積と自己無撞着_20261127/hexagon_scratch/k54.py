import numpy as np, sys
sys.path.insert(0,'.')
from scipy.sparse.linalg import LinearOperator, eigsh
import hexagon_exp6_54d_kappa_v0 as m
U0=m.build_54()
h=np.zeros(54,bool); h[:24]=True
cp=[np.zeros(54,bool) for _ in range(3)]
for c in range(3): cp[c][24+10*c:34+10*c]=True
def mask(A,B,C): return A[:,None,None]&B[None,:,None]&C[None,None,:]
hhh=mask(h,h,h); same=[mask(h,c,c)|mask(c,h,c)|mask(c,c,h) for c in cp]
def gram_rank(U):
    G=np.einsum('acd,bcd->ab',U,U); w=np.linalg.eigvalsh(G); nz=w[w>1e-10*w.max()]
    return len(nz), np.round(nz.min()/nz.max(),6)
def report(U):
    tot=np.sum(U*U); w=[np.sum(U[s]**2)/tot for s in same]; wh=np.sum(U[hhh]**2)/tot
    return f'hhh {wh:.4f} copies {np.round(w,4).tolist()} lambda {np.vdot(m.tri(U),U):+.6f} gram(rank,min/max) {gram_rank(U)}'
def G(U,k):
    P=m.tri(U); F=P/np.linalg.norm(P); W=(1-k)*U+k*F; return m.antisym(W/np.linalg.norm(W))
def run(U,k,N=3000):
    for _ in range(N): U=G(U,k)
    return U
def mu_extremes(U):
    P=m.tri(U); lam=np.vdot(P,U); n=U.size
    def L(v):
        V=m.antisym(v.reshape(U.shape)); V=V-np.vdot(V,U)*U
        W=m.antisym(m.dtri(U,V))/lam; W=W-np.vdot(W,U)*U; return W.ravel()
    op=LinearOperator((n,n),matvec=L,dtype=float); v0=m.antisym(np.sin(np.arange(n)*0.7+0.3).reshape(U.shape)).ravel()
    a=eigsh(op,k=4,which='LA',v0=v0,tol=1e-9,return_eigenvectors=False); b=eigsh(op,k=4,which='SA',v0=v0,tol=1e-9,return_eigenvectors=False)
    return np.max(a), np.min(b)
for k in (0.1,0.3,0.5,1.0):
    for sg in (1,-1):
        U=U0.copy(); U[same[0]]*=1+sg*1e-3; U/=np.linalg.norm(U)
        E=run(U,k)
        print(f'kappa {k} copy1 {"+" if sg>0 else "-"}1e-3 -> {report(E)}', flush=True)
        if k==0.3:
            mx,mn=mu_extremes(E); print(f'    endpoint pure-Tri multipliers in Lambda^3: mu_max {mx:.6f} mu_min {mn:.6f} -> kappa-stable range: {"none" if mx>1+1e-8 else f"kappa < {2/(1-mn):.6f}"}', flush=True)
