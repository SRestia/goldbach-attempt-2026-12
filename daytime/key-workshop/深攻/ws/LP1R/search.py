import math as M, numpy as np
from collections import Counter
from scipy import sparse
N=2**24
L=M.log(N)
def step(x):
    if x<=0:return 0.
    if x>=1:return 1.
    return 1/(1+M.exp(min(700,1/x-1/(1-x))))
def sieve():
    f=np.zeros(N//2,np.int32)
    for p in range(4095,2,-2):
        f[p*p//2::p]=p
    m=np.arange(3,N//2,2,dtype=np.int32)
    m=m[(f[m//2]>27)&(f[(N-m)//2]>27)]
    def fac(n):
        a=[]
        while (p:=int(f[n//2])):
            n//=p
            if n%p==0:return ()
            a.append(p)
        return (*a,n)
    out=[]
    for x in m.tolist():
        a,b=fac(x),fac(N-x)
        if a and b:out.append((x,a,b))
    return out
def divs(a):
    v=[(1,1)]
    for p in a:v+=[(d*p,-s) for d,s in v]
    return v
def rhs(r,b):
    return -sum(s*step((.49-M.log(d)/L)/.06)*M.log(r//d) for d,s in divs(b) if d<=3468)
def coeff(a):
    return sum(step((.26-M.log(p)/L)/.07) for p in a if p<=75)
def profit(a):
    return sum(M.log(p) for p in a if 243<=p<=1278)*coeff(a)
if __name__=="__main__":
    edges=sieve()
    for key,n in sorted(Counter((len(a),len(b)) for m,a,b in edges).items()):
        e=[(m,a,b) for m,a,b in edges if (len(a),len(b))==key]
        print(key,n)
        for group in [e,[v for v in e if v[1][0]*v[1][1]>3769]]:
            print(len(group),sum(profit(a)>0 for m,a,b in group),sum(abs(profit(a)*rhs(N-m,b)) for m,a,b in group)*2/(N*1.320324))
