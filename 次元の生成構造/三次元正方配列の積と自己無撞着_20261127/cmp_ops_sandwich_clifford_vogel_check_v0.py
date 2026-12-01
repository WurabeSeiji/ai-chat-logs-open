#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
cmp_ops_sandwich_clifford_vogel_check_v0.py   (Claude 検算, 2026-12-01)

速報 A〜F 総括論文の内容分析で用いた独立検算。同フォルダの他プログラムには依存しない
(八元数の積表は Cayley-Dickson で、su(n)・so(n) の構造定数は行列基底から自前で構成)。

 1. Tri(T)_j = sum_p M_p M_j M_p  (M_j = T[:, j, :]) の恒等式
    (※この項目だけ、恒等式確認用の一般テンソルに固定シード乱数を使う)
 2. Hurwitz 選別: M_0=1, M_a が Clifford 関係を満たせば Tri = ((2-n)M_0, (n-2)M_a)
 3. 八元数での写像 Phi(X) = sum_p M_p X M_p の固有値 (-6, 6, -2, 2)
 4. 八元数の周期 2 軌道の D(F^2) の乗数 (25/9, 1, 1/9, 0) と不安定 28 方向の所在
 5. 反ヤコビ平坦結晶 = su(N+k) から su(k)+u(1) を落とし su(N) ブロックに -k/N を掛けたもの
    (N,k)=(2,1): 7 次元 lambda=1/14,  (5,3): 54 次元 lambda=1/162
 6. so(5) の Sym^2 カシミール (Vogel の普遍分解の確認, Sp 系の帯外れ)

実行: python3 cmp_ops_sandwich_clifford_vogel_check_v0.py > results/cmp_ops_sandwich_clifford_vogel_check_v0.txt
依存: numpy のみ。所要 約 1 分。
"""
import numpy as np, itertools
np.set_printoptions(precision=6, suppress=True, linewidth=160)
def tri(T): return np.einsum('ipq,qjr,rpk->ijk',T,T,T,optimize=True)
def F(T):
    X=tri(T); return X/np.linalg.norm(X)
# ---------- Cayley-Dickson tables ----------
def conj(a):
    b=-a.copy(); b[0]=a[0]; return b
def cd_mul(a,b):
    n=len(a)
    if n==1: return a*b
    h=n//2; a1,a2=a[:h],a[h:]; b1,b2=b[:h],b[h:]
    return np.concatenate([cd_mul(a1,b1)-cd_mul(conj(b2),a2), cd_mul(b2,a1)+cd_mul(a2,conj(b1))])
def table(n):
    T=np.zeros((n,n,n))
    for i in range(n):
        for j in range(n):
            ei=np.zeros(n); ei[i]=1; ej=np.zeros(n); ej[j]=1
            T[i,j,:]=cd_mul(ei,ej)
    return T
print("== 1. Tri(T)_j = sum_p M_p M_j M_p  (M_j = T[:,j,:]) ==")
rng=np.random.default_rng(0); T=rng.standard_normal((5,5,5))
A=tri(T); B=np.stack([sum(T[:,p,:]@T[:,j,:]@T[:,p,:] for p in range(5)) for j in range(5)],axis=1)
print(" max diff:",abs(A-B).max())
print("== 2. Hurwitz selection from Clifford relations: Tri(M_0,M_a) = ((2-n)M_0,(n-2)M_a) ==")
for n,name in [(1,'R'),(2,'C'),(4,'H'),(8,'O'),(16,'S')]:
    T=table(n); X=tri(T)
    pred=np.zeros_like(T); pred[:,0,:]=(2-n)*T[:,0,:]; pred[:,1:,:]=(n-2)*T[:,1:,:]
    # Clifford check: anticommutators of M_a
    M=[T[:,j,:] for j in range(n)]
    cl=max([abs(M[a]@M[b]+M[b]@M[a]+2*(a==b)*np.eye(n)).max() for a in range(1,n) for b in range(1,n)] or [0])
    c=np.sum(T*X)/(np.linalg.norm(T)*np.linalg.norm(X)) if np.linalg.norm(X)>0 else float('nan')
    print(f" {name}: |Tri-pred|={abs(X-pred).max():.2e}  Clifford defect={cl:.1e}  cos(T,Tri T)={c}")
print("== 3. channel Phi(X)=sum_p M_p X M_p on End(R^8) for octonions ==")
O=table(8); M=[O[:,j,:] for j in range(8)]
Phi=np.zeros((64,64))
for a in range(64):
    E=np.zeros(64); E[a]=1; E=E.reshape(8,8)
    Phi[:,a]=sum(m@E@m for m in M).reshape(-1)
ev=np.round(np.linalg.eigvals(Phi).real,6); 
print(" eigenvalues:",{v:int((ev==v).sum()) for v in sorted(set(ev))})
print("== 4. D(F^2) at O ==")
def jac(Fn,U,eps=1e-6):
    n=U.size; J=np.zeros((n,n)); 
    for a in range(n):
        d=np.zeros(n); d[a]=eps; d=d.reshape(U.shape)
        J[:,a]=((Fn(U+d)-Fn(U-d))/(2*eps)).reshape(-1)
    return J
U=O/8; J2=jac(lambda X:F(F(X)),U)
w,V=np.linalg.eig(J2); w=w.real
for val in [25/9,1,1/9,0]: print(f"  mu={val:.4f}: count={(abs(w-val)<1e-4).sum()}")
idx=np.where(abs(w-25/9)<1e-4)[0]; Q,_=np.linalg.qr(V[:,idx].real)
P=Q@Q.T
def share(mask): 
    m=mask.reshape(-1).astype(float); return np.trace(P@np.diag(m))/28
nz=(abs(O)>0)
print("  unstable-28 weight on nonzero cells:",round(share(nz),6))
for name,mask in [('i=0 slice',np.fromfunction(lambda i,j,k:i==0,(8,8,8))),('j=0 slice',np.fromfunction(lambda i,j,k:j==0,(8,8,8))),('k=0 slice',np.fromfunction(lambda i,j,k:k==0,(8,8,8))),
                  ('none of i,j,k =0',np.fromfunction(lambda i,j,k:(i>0)&(j>0)&(k>0),(8,8,8)))]:
    print(f"  unstable-28 weight on {name}: {share(mask):.6f}")
# symmetric/antisym character of delta M_j in (i,k)
S=np.zeros((512,512)); 
for i,j,k in itertools.product(range(8),repeat=3):
    S[np.ravel_multi_index((i,j,k),(8,8,8)),np.ravel_multi_index((k,j,i),(8,8,8))]=1
print("  unstable-28: <swap(i,k)> =",round(np.trace(P@S)/28,6), "(+1: each dM_j symmetric, -1: antisymmetric)")
print("== 5. anti-Jacobi flat crystals as truncated su(N+k) ==")
def su_basis(n):
    B=[]
    for a in range(n):
        for b in range(a+1,n):
            X=np.zeros((n,n),complex); X[a,b]=1; X[b,a]=1; B.append((1j*X/2,(a,b)))
            X=np.zeros((n,n),complex); X[a,b]=-1j; X[b,a]=1j; B.append((1j*X/2,(a,b)))
    for l in range(1,n):
        X=np.zeros((n,n),complex)
        for a in range(l): X[a,a]=1
        X[l,l]=-l; X=X/np.sqrt(2*l*(l+1)); B.append((1j*X,('d',l)))
    return B
def trunc(N,k):
    n=N+k; B=su_basis(n)
    hidx=[t for t,(X,lab) in enumerate(B) if (lab[0]=='d' and lab[1]<N) or (lab[0]!='d' and lab[1]<N)]
    vidx=[t for t,(X,lab) in enumerate(B) if lab[0]!='d' and lab[0]<N and lab[1]>=N]
    sel=hidx+vidx; Xs=[B[t][0] for t in sel]; d=len(sel); dh=len(hidx)
    G=np.array([[(-2*np.trace(x@y)).real for y in Xs] for x in Xs])
    f=np.zeros((d,d,d))
    for a in range(d):
        for b in range(d):
            C=Xs[a]@Xs[b]-Xs[b]@Xs[a]
            f[a,b,:]=[(-2*np.trace(C@y)).real for y in Xs]
    typ=np.array([0]*dh+[1]*(d-dh))
    nv=typ[:,None,None]+typ[None,:,None]+typ[None,None,:]
    r=-k/N
    T=np.where(nv==0,r*f,np.where(nv==2,f,0.0))
    Un=T/np.linalg.norm(T); X=tri(Un); lam=np.sum(X*Un)
    Gm=np.einsum('acd,bcd->ab',Un,Un); e=np.linalg.eigvalsh(Gm)
    print(f" su({n}) -> su({N}) + {k}(N+Nbar): dim={d}, r={r:.4f}, lambda={lam:.12f}, residual={np.linalg.norm(X-lam*Un):.1e}, Gram eig min/max={e.min():.10f}/{e.max():.10f}, 1/dim={1/d:.10f}")
    return lam
l=trunc(2,1); print("   1/14 =",1/14)
l=trunc(5,3); print("   1/162=",1/162)
print("== 6. Sym^2 Casimir spectrum of so(5) (Vogel check: 0, 2h-b, 2h-g, 2h+2) ==")
def so_f(n):
    pairs=[(a,b) for a in range(n) for b in range(a+1,n)]; Xs=[]
    for a,b in pairs:
        X=np.zeros((n,n)); X[a,b]=1; X[b,a]=-1; Xs.append(X)
    d=len(Xs); f=np.zeros((d,d,d))
    for a in range(d):
        for b in range(d):
            C=Xs[a]@Xs[b]-Xs[b]@Xs[a]
            f[a,b,:]=[np.trace(C@y.T)/2 for y in Xs]
    return f
f=so_f(5); d=10; h=np.einsum('abc,dbc->ad',f,f)[0,0]; 
print("  sum ff =",h,"(rescale to h_dual=3)"); f=f*np.sqrt(3/h); hv=3
Tm=[-f[a] for a in range(d)]
sym=[(a,b) for a in range(d) for b in range(a,d)]
C=np.zeros((len(sym),len(sym)))
for s,(a,b) in enumerate(sym):
    S=np.zeros((d,d)); S[a,b]=S[b,a]=1
    R=2*hv*S+2*sum(t@S@t for t in Tm)
    C[:,s]=[R[p,q] for p,q in sym]
ev=np.round(np.linalg.eigvals(C).real,5); print("  C2 on Sym^2(so5):",{v:int((ev==v).sum()) for v in sorted(set(ev))})
print("  -> mu=3-C2/h:",{v:round(3-v/hv,4) for v in sorted(set(ev))})
