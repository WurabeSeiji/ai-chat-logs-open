import numpy as np, itertools
def from_basis(B):
    """B: list of real antisymmetric/antihermitian-as-real matrices spanning a compact Lie algebra (orthonormalized here).
    returns f with sum_bc f_abc f_dbc = h delta (h computed) and h."""
    d=len(B)
    G=np.array([[np.trace(a.T@b) for b in B] for a in B]); w,U=np.linalg.eigh(G)
    B=[sum(U[k,m]*B[k] for k in range(d))/np.sqrt(w[m]) for m in range(d)]
    f=np.zeros((d,d,d))
    for a in range(d):
        for b in range(d):
            C=B[a]@B[b]-B[b]@B[a]
            for c in range(d): f[a,b,c]=np.trace(B[c].T@C)
    K=np.einsum('abc,dbc->ad',f,f); h=K[0,0]
    assert np.allclose(K,h*np.eye(d))
    return f
def so(n):
    B=[]
    for i,j in itertools.combinations(range(n),2):
        E=np.zeros((n,n));E[i,j]=1;E[j,i]=-1;B.append(E)
    return from_basis(B)
def su(n):
    # realify su(n) acting on C^n=R^{2n}
    B=[]
    def real(M): return np.block([[M.real,-M.imag],[M.imag,M.real]])
    for i,j in itertools.combinations(range(n),2):
        E=np.zeros((n,n),complex);E[i,j]=1;E[j,i]=-1;B.append(real(E))
        E=np.zeros((n,n),complex);E[i,j]=1j;E[j,i]=1j;B.append(real(E))
    for k in range(1,n):
        E=np.zeros((n,n),complex)
        for i in range(k):E[i,i]=1j
        E[k,k]=-1j*k;B.append(real(E))
    return from_basis(B)
def sp(n):
    B=[]
    J=np.block([[np.zeros((n,n)),np.eye(n)],[-np.eye(n),np.zeros((n,n))]])
    # sp(n) compact = u(2n) ∩ sp(2n,C): realified via quaternionic; use matrices X in so(4n) commuting with complex+quaternionic structure: simpler: sample basis by solving
    m=2*n
    def real(M): return np.block([[M.real,-M.imag],[M.imag,M.real]])
    cand=[]
    for i,j in itertools.product(range(m),repeat=2):
        for z in (1,1j):
            E=np.zeros((m,m),complex);E[i,j]=z;cand.append(E)
    # conditions: X^dagger=-X, X^T J + J X=0
    rows=[]
    vecs=[]
    for E in cand: vecs.append(np.concatenate([(E+E.conj().T).ravel(),(E.T@J+J@E).ravel()]))
    M=np.array(vecs).T; M=np.vstack([M.real,M.imag])
    u,s,vt=np.linalg.svd(M); null=vt[(s>1e-9).sum():]
    B=[real(sum(c*E for c,E in zip(v,cand))) for v in null]
    return from_basis(B)
