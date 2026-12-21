import numpy as np
from scipy.integrate import quad
from scipy.special import ive
def g(z):
    f=lambda t: np.prod([ive(abs(zi),2*t) for zi in z])
    a,_=quad(f,0,50,limit=400); b,_=quad(f,50,np.inf,limit=400)
    return a+b
E=[np.array(v) for v in [(1,0,0),(-1,0,0),(0,1,0),(0,-1,0),(0,0,1),(0,0,-1)]]
pts=E+[np.zeros(3,int)]
cache={}
def gg(d):
    k=tuple(sorted(abs(int(x)) for x in d))
    if k not in cache: cache[k]=g(k)
    return cache[k]
Gam=6*(gg((1,0,0))-gg((1,1,0))); alpha=6*gg((0,0,0))-1
print("g0",gg((0,0,0)),"Gamma",Gam,"alpha",alpha)
for l in [1,2,3,4]:
    n=len(pts)
    G0=np.array([[gg(pts[a]-pts[b])/l for b in range(n)] for a in range(n)])
    # V: rows z in N (idx 0..5): (Vf)(z) = -(f(z)-f(0))
    V=np.zeros((n,n))
    for a in range(6): V[a,a]=-1; V[a,6]=1
    # L^{-1} = (I + G0 V)^{-1} G0 restricted (exact since V supported in pts)
    Linv=np.linalg.solve(np.eye(n)+G0@V,G0)
    Gocc=Linv[0,0]+Linv[0,1]
    print("l",l,"G",Gocc,"2Gam/(3(l-Gam))",2*Gam/(3*(l-Gam)))
