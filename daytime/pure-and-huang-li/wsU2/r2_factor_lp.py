"""Exploratory finite primal LP in factor log simplex. Not a proof."""
import sys
from math import prod, factorial, log, exp
from collections import Counter
from itertools import combinations
import numpy as np
from scipy.sparse import coo_matrix,vstack,diags
from scipy.optimize import linprog

C=exp(-np.euler_gamma)
def sieves(L=2000):
    X=np.arange(0,40*L+1)/L
    UP=np.full(X.size,2.)
    LO=np.zeros_like(UP)
    for j in range(2,40):
        LO[j*L+1:(j+1)*L+1]=LO[j*L]+np.cumsum(UP[(j-1)*L:j*L]/(X[(j-1)*L:j*L]+.5/L))/L
        UP[j*L+1:(j+1)*L+1]=UP[j*L]+np.cumsum(LO[(j-1)*L:j*L]/(X[(j-1)*L:j*L]+.5/L))/L
    return X,LO,UP

def part(M,a):
    if M>=a: yield (M,)
    for b in range(a,M//2+1):
        for r in part(M-b,b):
            yield (b,)+r

def norm(row):
    return prod(row)*prod(factorial(c) for c in Counter(row).values())

def perm(M,cap=1.,other=4.,lower=0,level=.5,nlayers=2):
    index={}
    rr,cc,dd,cols,bds=[],[],[],[],[]
    for i,row in enumerate(part(M,1)):
        cols.append(row)
        if i==0:bds.append((None,None))
        else:
            w=M/norm(row)
            bds.append((w*lower if len(row)<=nlayers else 0, w*(cap if len(row)<=nlayers else other)))
        faces={():1}
        for v in row:
            for R,c in list(faces.items()):
                if sum(R)+v<=M*level:
                    faces[R+(v,)]=faces.get(R+(v,),0)+c
        for R,c in faces.items():
            rr.append(index.setdefault(R,len(index)))
            cc.append(i)
            dd.append(c)
    A=coo_matrix((dd,(rr,cc)),shape=(len(index),len(cols))).tocsr()
    D=np.array([M/norm(R) for R in index])
    obj=np.zeros(len(cols))
    obj[0]=1
    res=linprog(obj,A_eq=A,b_eq=D,bounds=bds,method='highs')
    print(M,cap,other,lower,level,nlayers,A.shape,res.fun,flush=True)
    return res,index,A,cols

def solve(M,t,K=3,cap=1., output=True,lowercap=0.,full=False):
    # t is first lattice site, effective minimum log share a
    a=(t-.5)/M
    X,LO,UP=sieves()
    cols,upper,lower=[],[],[]
    index,rr,cc,dd={():0},[],[],[]
    for v,row in enumerate(part(M,t)):
        n=len(row)
        cols.append(row)
        mu=M/norm(row)
        upper.append(mu*(cap if n==2 else 4))
        lower.append(mu*(lowercap if n==2 else 0))
        for k in range(min(n-1,K)+1):
            for R,c in Counter(combinations(row,k)).items():
                if sum(R)*2>=M:continue
                r=index.setdefault(R,len(index))
                rr.append(r)
                cc.append(v)
                dd.append(float(c))
    A=coo_matrix((dd,(rr,cc)),shape=(len(index),len(cols))).tocsr()
    rem=np.array([.5-sum(R)/M for R in index])
    wt=np.array([1/norm(R) for R in index])
    U=wt*np.interp(rem/a,X,UP)/rem
    D=wt*np.interp(rem/a,X,LO)/rem
    b=np.array([n==1 for n in map(len,cols)],float)
    # objective dual margin: allow G signed
    lower[0]=None
    res=linprog(b,vstack([A,-A]),np.r_[U,-D],bounds=list(zip(lower,upper)), method='highs')
    print("M",M,"a",round(a,5),"K",K,"k2",lowercap,cap,"shape",A.shape,"val",res.fun,flush=True)
    if output and res.success:
        dual=res.ineqlin.marginals
        y=dual[:len(index)]-dual[len(index):]
        print("duals",[(r,round(u,3)) for r,u in zip(index,y) if abs(u)>.001][:150])
        w=A.T@y
        for k in range(1,1+M//t):
            sel=np.array([len(row)==k for row in cols])
            if not any(sel): continue
            predict=sum(M/norm(row) for row in cols if len(row)==k)
            print("k",k,round(predict,4),round(res.x[sel].sum(),4),round(w[sel].min(),4),round(w[sel].max(),4),round(w[sel]@res.x[sel],4))
        if full:
            print([(row,round(v,3)) for row,v in zip(cols,w) if v>0.001][:100])
    return res
if __name__=="__main__":
    if len(sys.argv)>1:
        solve(int(sys.argv[1]),int(sys.argv[2]),int(sys.argv[3]),*map(float,sys.argv[4:]))
    else:
        for t in range(5,17):
            solve(80,t,K=4,output=False)
