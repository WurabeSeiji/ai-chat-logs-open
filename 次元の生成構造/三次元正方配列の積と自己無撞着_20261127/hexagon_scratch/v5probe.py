import numpy as np
s7=np.sqrt(7); s42=np.sqrt(42)
def tri(x):
    x0,x1,x2,x3,x4=x
    return np.array([x0**3+x1*x2*x3/s7, x0*x1*x2/s7+x1**2*x3/7+x1*x4**2/7, x0*x1*x3/s7+x2**3/7-x2*x4**2/7,
            x0*x2*x3/s7+x1*x3**2/7+x3*x4**2/7, -2/7*x1*x3*x4+x2**2*x4/7+x4**3/14])
def F(x): y=tri(x); return y/np.linalg.norm(y)
xO=np.array([1,s7,s7,-s7,s42])/8; xOt=F(xO)
xphi=np.array([0,0,0,0,1.]); u=np.array([1,s7,s7,-s7,0])/np.sqrt(22)
e000=np.array([1.,0,0,0,0])
def d(a,b): return min(np.linalg.norm(a-b),np.linalg.norm(a+b))
def classify(x,N=20000):
    for n in range(N): x=F(x)
    dO=min(d(x,xO),d(x,xOt)); de=d(x,e000); dp=d(x,xphi)
    return dO,de,dp,x
for deg in np.arange(-90,91,5):
    th=np.radians(deg); x=np.cos(th)*xphi+np.sin(th)*u
    dO,de,dp,xe=classify(x)
    tag='O' if dO<0.02 else ('e000' if de<1e-6 else ('phi' if dp<1e-6 else 'other'))
    print(f'theta={deg:4d}  eps=tan={np.tan(th) if abs(deg)<90 else np.inf:9.3g}  dO={dO:.2e} de000={de:.2e} dphi={dp:.2e}  -> {tag}  end={np.round(xe,4)}')
