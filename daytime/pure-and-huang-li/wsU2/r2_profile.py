"""Importance sampling for small k; floating estimates only. Experiments, no analytic guarantees."""
from math import lgamma,exp
import numpy as np
from scipy.optimize import linprog
from scipy.sparse import vstack,hstack,eye


def samples(rng,k,n,b,theta):
    # symmetry removes one coordinate by solving complement, one extra factor by differencing.
    out=[]
    for lo in range(0,n,max(8,1_000_000//(1<<k))):
        m=min(max(8,1_000_000//(1<<k)),n-lo)
        a=np.sort(rng.dirichlet([theta]*k,m),axis=1)
        weight=np.exp(k*lgamma(theta)-lgamma(k*theta)-lgamma(1+k)-theta*np.sum(np.log(a),axis=1))
        x=np.ones((m,1))
        s=np.ones(1)
        for j in range(1,k):
            x=np.column_stack((x,x-2*a[:,j,None]))
            s=np.r_[s,-s]
        # diff power computed via stable rec
        tx=np.maximum(x,0)
        ty=np.maximum(x-2*a[:,0,None],0)
        d=np.minimum(tx,2*a[:,0,None])
        curr=d
        u=np.empty((m,b))
        z=1
        for j in range(1,b+1):
            if j>1:
                z=ty*z
                curr=tx*curr+d*z
            v=np.sum(curr*s,axis=1)
            if k>j and (k-j)%2==0:
                v*=0
            if k>j+1:
                v[a[:,-1]>=.5]=0
            u[:,j-1]=v*weight
        out.append(u)
    return np.concatenate(out)


def data(seed,ns,b,theta=.36):
    rng=np.random.default_rng(seed)
    out={}
    for k,n in enumerate(ns,start=2):
        x=samples(rng,k,n,b,theta)
        out[k]=x
        print(k,np.round(np.mean(x,0),4),np.round(np.mean(abs(x),0),4),flush=True)
    return out


def optimize(tab,start=3,goal=1.,min_degree=2):
    b=next(iter(tab.values())).shape[1]
    # cutting planes over the positive parts of layer weights
    w=np.arange(1,b+1)*2.
    L=np.zeros(b)
    for k,x in tab.items():
        L+= np.mean(x,0)*(goal if k<start else 0)
    vec=np.zeros(b)
    vec[min_degree-1]=1
    A=[np.r_[w,-1]]
    for step in range(50):
        slope=w.copy()
        for k,x in tab.items():
            idx=np.sum(x*vec,axis=1)>0
            slope-=(goal if k<start else 4)*np.sum(x[idx,:],axis=0)/x.shape[0]
        A.append(np.r_[slope,-1])
        g=linprog(np.r_[np.zeros(b),-1],-np.array(A),np.zeros(len(A)),
                     np.r_[np.ones(b),0][None,:], [1.],
                     bounds=[(0,0)]*(min_degree-1)+[(-10.,10.)]*(b-min_degree+1)+[(None,None)],method="highs")
        if not g.success:break
        delta=-g.fun-float(np.dot(slope,vec))
        if step%10==0 or delta<1e-4:
            print('round',step,-g.fun,delta,np.round(vec,5))
        if delta<1e-4:break
        vec=g.x[:-1]
    print("slope",w@vec,"layers",[(k,round(float(np.mean(np.maximum(np.sum(x*vec,axis=1),0))),4)) for k,x in tab.items()])
    return vec


if __name__=="__main__":
    table=data(2541,[25000]*8+[16000,8000,4000],7)
    for order in (1,2):
        optimize(table,min_degree=order)
