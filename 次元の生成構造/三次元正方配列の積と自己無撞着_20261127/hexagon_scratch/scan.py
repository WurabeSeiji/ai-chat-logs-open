import numpy as np, sys, json, time
sys.path.insert(0,'.')
sys.path.insert(0,'/private/tmp/claude-501/-Users-kiharahanakira-GitHub-ai-chat-logs-open/ae93e6c8-5a9c-403d-8dfe-10c7bd513302/scratchpad/exp2')
from hexagon_exp1_composition_tables_exact_v0 import table
O=np.array(table(8),dtype=float); U0=O/np.linalg.norm(O)
path=np.einsum_path('ipq,qjr,rpk->ijk',U0,U0,U0,optimize='optimal')[0]
def tri(T): return np.einsum('ipq,qjr,rpk->ijk',T,T,T,optimize=path)
def F(T): P=tri(T); n=np.linalg.norm(P); return P/n if n>0 else P
exec(open('/private/tmp/claude-501/-Users-kiharahanakira-GitHub-ai-chat-logs-open/ae93e6c8-5a9c-403d-8dfe-10c7bd513302/scratchpad/exp2/probe.py').read().split("print('orbit residual of O8:'")[0].split("def orbit_res")[1].join(["def orbit_res",""])) if False else None
def orbit_res(U):
    M=[U[:,j,:] for j in range(8)]
    G=np.array([[np.trace(M[a]@M[b]) for b in range(8)] for a in range(8)]); G=(G+G.T)/2
    w,Q=np.linalg.eigh(G); pos=np.sum(w>0)
    if pos==1: i0=np.argmax(w)
    elif pos==7: i0=np.argmin(w)
    else: return 9.9
    Mr=[sum(Q[b,j]*M[b] for b in range(8)) for j in range(8)]
    m0=np.trace(Mr[i0])/8
    if abs(m0)<1e-14: return 9.9
    r0=np.linalg.norm(Mr[i0]-m0*np.eye(8))/np.linalg.norm(Mr[i0])
    N=[Mr[j]/m0 for j in range(8) if j!=i0]; r1=0
    for a in range(7):
        for b in range(a,7):
            C=N[a]@N[b]+N[b]@N[a]+(2*np.eye(8) if a==b else 0); r1=max(r1,np.max(np.abs(C)))
    return max(r0,r1)
K=3000
nz=[tuple(int(v) for v in x) for x in np.argwhere(O!=0)]; zc=[tuple(int(v) for v in x) for x in np.argwhere(O==0)]
epss=[10**(-8+0.5*i) for i in range(17)]
res=[]
t=time.time()
for cell in nz:
    for sg in (1,-1):
        for e in epss:
            U=U0.copy(); U[cell]+=sg*e; U/=np.linalg.norm(U)
            for n in range(K): U=F(U)
            r2=float(np.linalg.norm(F(F(U))-U)); ro=float(orbit_res(U))
            res.append(dict(kind='nz',cell=cell,sign=sg,eps=e,r2=r2,orb=ro))
print('nz done',time.time()-t,flush=True)
for cell in zc:
    U=U0.copy(); U[cell]+=1e-8; U/=np.linalg.norm(U)
    dep=None
    for n in range(K):
        U=F(U)
        if dep is None and n%10==9 and orbit_res(U)>0.5: dep=n+1
    res.append(dict(kind='zc',cell=cell,sign=1,eps=1e-8,r2=float(np.linalg.norm(F(F(U))-U)),orb=float(orbit_res(U)),depart_step=dep))
json.dump(res,open('/private/tmp/claude-501/-Users-kiharahanakira-GitHub-ai-chat-logs-open/ae93e6c8-5a9c-403d-8dfe-10c7bd513302/scratchpad/exp2/scan.json','w'))
print('done',time.time()-t)
