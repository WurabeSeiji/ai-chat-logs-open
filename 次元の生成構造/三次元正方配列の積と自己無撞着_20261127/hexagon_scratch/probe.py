import numpy as np, sys
sys.path.insert(0,'.')
from hexagon_exp1_composition_tables_exact_v0 import table
O=np.array(table(8),dtype=float); U0=O/np.linalg.norm(O)
def tri(T): return np.einsum('ipq,qjr,rpk->ijk',T,T,T,optimize=True)
def F(T): P=tri(T); return P/np.linalg.norm(P)
def orbit_res(U):
    M=[U[:,j,:] for j in range(8)]
    G=np.array([[np.trace(M[a]@M[b]) for b in range(8)] for a in range(8)]); G=(G+G.T)/2
    w,Q=np.linalg.eigh(G)
    # one eigenvalue of sign opposite to the other seven
    pos=np.sum(w>0)
    if pos==1: i0=np.argmax(w)
    elif pos==7: i0=np.argmin(w)
    else: return 9.9,w
    Mr=[sum(Q[b,j]*M[b] for b in range(8)) for j in range(8)]
    m0=np.trace(Mr[i0])/8
    if abs(m0)<1e-14: return 9.9,w
    r0=np.linalg.norm(Mr[i0]-m0*np.eye(8))/np.linalg.norm(Mr[i0])
    N=[Mr[j]/m0 for j in range(8) if j!=i0]
    r1=0
    for a in range(7):
        for b in range(a,7):
            C=N[a]@N[b]+N[b]@N[a]+(2*np.eye(8) if a==b else 0)
            r1=max(r1,np.max(np.abs(C)))
    return max(r0,r1),w
print('orbit residual of O8:',orbit_res(U0)[0])
# a symmetry-moved O8: X random-ish GL, Y orthogonal
X=np.eye(8)+0.3*np.sin(np.arange(64).reshape(8,8)); Y,_=np.linalg.qr(np.cos(np.arange(64).reshape(8,8)+1))
g=np.einsum('ia,jb,ck,abc->ijk',X,Y,np.linalg.inv(X),O); g/=np.linalg.norm(g)
print('orbit residual of g.O8:',orbit_res(g)[0], ' period2 resid', np.linalg.norm(F(F(g))-g))
nz=[tuple(x) for x in np.argwhere(O!=0)]; zc=[tuple(x) for x in np.argwhere(O==0)]
for cell,label in [(nz[5],'nonzero'),(zc[7],'zero')]:
  for eps in [1e-6,1e-3,1e-2,0.1,0.3]:
    U=U0.copy(); U[cell]+=eps; U/=np.linalg.norm(U)
    out=[]
    for n in range(1,4001):
        U=F(U)
        if n in (10,100,1000,4000):
            r2=np.linalg.norm(F(F(U))-U); ro=orbit_res(U)[0]
            out.append(f'n{n}: r2={r2:.1e} orb={ro:.1e}')
    print(label,cell,eps,' | '.join(out))
