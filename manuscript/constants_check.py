"""有限矩阵和幂次的精确核算。只作审稿辅助，不验证渐近分析。"""
from fractions import Fraction as F
from itertools import product
from math import comb

def lower(l,n,k):
    return F(comb(n,k),comb(l,k)) if k<=l else F(0)

def add(out,key,v):
    out[key]=out.get(key,0)+v

def apply_A(l,m,r,vec):
    z={}
    for (a,b),val in vec.items():
        c=lower(l,a,m)*lower(l,b,r)
        if c:
            add(z,(a-m,b-r),c*val)
    return z

def apply_H(l,vec):
    z={}
    for (a,b),val in vec.items():
        for dest,w in [((a-1,b+1),a*(l-b)),((a+1,b-1),b*(l-a))]:
            if w:
                add(z,(a,b),val*F(w,2))
                add(z,dest,-val*F(w,2))
    return z

def check(l):
    # 每格以所有 n 个下槽的基向量的算术平均为基。
    # A_X 对指定 m,r 槽作条件采样，H 为单条格边。
    for a,b,m,r in product(range(l+1),repeat=4):
        vec={(a,b):F(1)}
        A=apply_A(l,m,r,vec)
        diff=apply_A(l,m,r,apply_H(l,vec))
        for key,x in apply_H(l,A).items():
            add(diff,key,-x)
        # 减去 L A，再加 D。b_j^dagger 只补回刚移走的槽。
        for d,w,v in [(-1,m*(l-r),(m,r+1)),(1,r*(l-m),(m+1,r))]:
            if not w:
                continue
            for key,x in A.items():
                add(diff,key,-F(w,2)*x)
            for key,x in apply_A(l,m+d,r-d,vec).items():
                add(diff,key,F(w,2)*x)
            for (i,j),x in apply_A(l,*v,vec).items():
                add(diff,(i,j+1),-d*w*x)
                add(diff,(i+1,j),d*w*x)
        assert all(x==0 for x in diff.values()),(l,a,b,m,r,diff)
    return (l+1)**4

def powers():
    # 无星损失前，r=lambda^x。逐仿射项取两个端点。
    soft=F(31,10)
    for x in (F(1),soft):
        assert min(15-2*x,9,8+x,F(15,2)+x,(23-x)/2)>=F(17,2)
        assert min(12-x,9,F(17,2)+x/2,8+x/2)>=F(17,2)
    assert 5+soft>8 and 3*soft>8
    # 高通必须严格不带星号。
    d=F(1,10000)
    for x in (0,1-d):
        assert min(12-4*x,9-x)>8
    print("shell endpoints passed (before starred losses)")

if __name__=='__main__':
    print("equation (3), exact two-site cases:",sum(check(l) for l in range(1,9)))
    powers()

