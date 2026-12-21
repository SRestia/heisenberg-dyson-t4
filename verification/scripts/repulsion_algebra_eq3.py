# Check eq.(3): tau A_X=[A_X,H] = (L_k A)_X - D_X on the symmetric subspace, two sites x,y, l slots each.
import numpy as np, itertools
from functools import reduce
def run(l):
    n=2*l  # slots 0..l-1 at x, l..2l-1 at y
    sp=np.array([[0,1],[0,0]],float)  # sigma^+ : |down>=e1 -> |up>=e0 ; basis e0=up,e1=down
    I2=np.eye(2)
    def op(single,k):
        return reduce(np.kron,[single if j==k else I2 for j in range(n)])
    b=[op(sp,k) for k in range(n)]
    dim=2**n
    def swap(i,j):
        P=np.zeros((dim,dim))
        for s in range(dim):
            bits=[(s>>(n-1-q))&1 for q in range(n)]
            bits[i],bits[j]=bits[j],bits[i]
            t=sum(bit<<(n-1-q) for q,bit in enumerate(bits))
            P[t,s]=1
        return P
    H=sum((np.eye(dim)-swap(i,j))/2 for i in range(l) for j in range(l,2*l))
    # symmetric projector: average over permutations within each site
    perms=[]
    def permop(px,py):
        P=np.zeros((dim,dim))
        full=list(px)+[l+q for q in py]
        for s in range(dim):
            bits=[(s>>(n-1-q))&1 for q in range(n)]
            nb=[0]*n
            for q in range(n): nb[full[q]]=bits[q]
            t=sum(bit<<(n-1-q) for q,bit in enumerate(nb))
            P[t,s]=1
        return P
    Ps=[permop(px,py) for px in itertools.permutations(range(l)) for py in itertools.permutations(range(l))]
    Sym=sum(Ps)/len(Ps)
    def bX(X): return reduce(np.matmul,[b[i] for i in X],np.eye(dim))
    maxerr=0
    for k in range(1,l+2):
        for X in itertools.combinations(range(n),k):
            A=Sym@bX(X)@Sym
            lhs=A@H-H@A
            L=np.zeros((dim,dim)); D=np.zeros((dim,dim))
            for i in X:
                nbrs=range(l,2*l) if i<l else range(l)
                for j in nbrs:
                    if j in X: continue
                    Y=tuple(sorted([q for q in X if q!=i]+[j]))
                    L+=0.5*(A-Sym@bX(Y)@Sym)
                    D+=Sym@((b[j].T-b[i].T)@bX(tuple(sorted(X+(j,)))))@Sym
            rhs=L-D
            maxerr=max(maxerr,np.abs(lhs-rhs).max())
    # spin-level check of D_x for k=1 and n-expansion
    return maxerr
for l in (1,2,3):
    print("l=",l,"max |[A_X,H]-(L A - D)| =",run(l))
