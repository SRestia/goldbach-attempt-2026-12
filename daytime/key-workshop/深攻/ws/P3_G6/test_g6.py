import os
for name in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','NUMBA_NUM_THREADS'):
    os.environ[name]='1'
from math import log, exp, sqrt, e, isqrt
import numpy as np
from numba import njit
import csv, time

@njit
def sieve(n):
    s=np.zeros(n//2,np.uint16)
    s[0]=1
    p=3
    while p*p<n:
        if s[p//2]==0:
            for j in range(p*p//2,n//2,p):
                if not s[j]: s[j]=p
        p+=2
    return s

@njit
def run(n,s,u,i):
    L=log(n)
    Q=int(n**.75)
    z=exp(.35*L**.8)
    v=exp(sqrt(L))
    alpha=1/(1+2*e)
    norm=2.
    for p in range(3,int(v)+1,2):
        if s[p//2]==0: norm*=p/(p-1.)
    # indexed by m//2 for odd m, r=n-m
    g=np.zeros(n//4,np.int8)
    b=np.zeros((5,18))
    cost=np.zeros((5,3))
    fac=np.empty(10,np.int64)
    vec=np.zeros(18)
    index=np.zeros(n//4,np.int32)
    size=0
    for j in range(n//4):
        a=s[n//2-1-j]
        if a==0 or a>z: size+=1
    # Five signs and nonempty blocks per rough squarefree r
    signs=np.zeros((size+1,5),np.int8)
    blocks=np.zeros((size+1,9),np.uint8)
    weights=np.zeros((size+1,8))
    pos=0
    for m in range(1,n//2,2):
        r=n-m
        j=m//2
        t=r//2
        p=s[t]
        pm=s[j]
        if p==0:
            g[j]=-1
            if pm==0:
                u[t]=-u[j]
        elif p**3<=r and p>=r**alpha and s[(r//p)//2]==0:
            g[j]=1
        if p!=0 and p<=z: continue
        x=r
        nf=0
        chi=1
        ci=1
        while x>1:
            a=int(s[x//2])
            if not a: a=x
            x//=a
            if x%a==0:
                nf=0
                break
            fac[nf]=a
            nf+=1
            chi*=u[a//2]
            ci*=i[a//2]
        if nf==0: continue
        mu=1-2*(nf%2)
        vec[:]=0.
        vec[0]=.5
        lr=log(r)
        for mask in range(1,(1<<nf)):
            d=1
            sign=1
            for l in range(nf):
                if (mask>>l)&1:
                    d*=fac[l]
                    sign=-sign
            if d*d>=r: continue
            ld=log(d)
            a=.5-ld/lr
            k=a/.02-1.
            if k<=0: continue
            if k<1: a/=1.+exp(min(700.,1/k-1/(1-k)))
            vec[int(ld/log(2.))]+=sign*a
        pos+=1
        index[j]=pos
        signs[pos,0]=mu
        signs[pos,1]=1-(1+chi)*(1-mu)
        signs[pos,2]=1
        signs[pos,3]=mu+(p==0 or p>v)
        signs[pos,4]=1-(1+ci)*(1-mu)
        used=0
        for l in range(18):
            if vec[l]!=0:
                assert used<8
                blocks[pos,used]=l+1
                weights[pos,used]=vec[l]
                used+=1
        w=log(m) if pm==0 else 0.
        ha=norm*(1+mu*(p==0 or p>v)) if (pm==0 or pm>v or m==1) else 0.
        H=vec.sum()
        G=(p==0)-(1-mu)*H
        for l in range(5):
            src=w
            c=1
            if l==1:
                src*=1+u[j]
                c=1+chi
            if l==2: c=1+mu
            if l==3: src=ha
            if l==4:
                src*=1+i[j]
                c=1+ci
            mult=src*(1-c*(1-mu))
            for k in range(18): b[l,k]+=mult*vec[k]
            cost[l,0]+=src*H
            cost[l,1]+=src*c*G
            cost[l,2]+=src*c*(p==0)
    out=np.zeros(6)
    row=np.zeros(6)
    diag=0.
    for x in range(Q+1+(Q%2),2*Q+1,2):
        row[:]=0.
        for m in range(3*x,n//2,2*x):
            j=m//2
            val=g[j]
            if not val: continue
            t=(n-m)//2
            diag+=1
            row[0]+=val
            row[1]+=1 if val==1 else -1-2*u[t]
            row[2]+=1
            if val==1: row[3]+=1+(s[t]>v)
            row[4]+=1 if val==1 else -1-2*i[t]
            row[5]+=2 if val==1 else 0
        for k in range(6): out[k]+=row[k]**2
    full=np.zeros(5)
    fd=0.
    q=1
    while 2*q<=n**.49: q*=2
    zrow=np.zeros((18,5))
    touched=np.zeros(18,np.int8)
    while q<n/(2*exp(L/(30000*log(L)))):
        for x in range(q+1,min(2*q,n//6+1),2):
            for m in range(3*x,n//2,2*x):
                idx=index[m//2]
                if idx==0: continue
                j=0
                while blocks[idx,j]:
                    k=blocks[idx,j]-1
                    touched[k]=1
                    a=weights[idx,j]
                    fd+=q*a*a
                    for l in range(5): zrow[k,l]+=signs[idx,l]*a
                    j+=1
            for k in range(18):
                if touched[k]:
                    for l in range(5):
                        full[l]+=q*zrow[k,l]**2
                        zrow[k,l]=0.
                    touched[k]=0
        q*=2
    return b,cost,out,diag,full,fd

def singular(n):
    S=1.320323631693739
    while n%2==0:n//=2
    for p in range(3,isqrt(n)+1,2):
        if n%p==0:
            S*=(p-1)/(p-2)
            while n%p==0:n//=p
    if n>1:S*=(n-1)/(n-2)
    return S

if __name__=='__main__':
    start=time.time()
    cases=sorted([2**k for k in range(20,31)]+[2042040,9699690,223092870])
    s=sieve(max(cases))
    print('sieve',time.time()-start,flush=True)
    assert sum(s[:5000]==0)==1228
    with open('measure.csv','w',newline='') as f:
        writer=csv.writer(f)
        labels='true U lambda HA2 independent'.split()
        writer.writerow(['N','S','Q','diag','R','R_off','R_U','R_plus','R_HA2_bias','R_ind','R_2semi','V','V_U','V_lambda','V_HA2_bias','V_ind','V_diag']+
                        [q+'_'+k for k in labels for q in ['D','O','C','P','B0']])
        for n in cases:
            L=log(n)
            S=singular(n)
            M=S*n/(2*L)
            rng=np.random.default_rng(n)
            u,i=[rng.integers(0,2,n//2,dtype=np.int8)*2-1 for _ in range(2)]
            if n//2%2: u[n//4]=-1
            b,cost,out,diag,full,fd=run(n,s,u,i)
            del u,i
            assert np.max(abs(cost[:,0]+cost[:,1]-b.sum(axis=1)-cost[:,2]))<1.e-7*M
            assert np.all(cost[1:4,2]==0.)
            D=abs(b).sum(axis=1)/M
            Q=int(n**.75)
            fac=L**5.2/n**2
            values=np.r_[diag,out[0],out[0]-diag,out[1:]]*(Q*fac/4.)
            writer.writerow([n,S,Q,*values,*(full*fac),fd*fac]+
                            [v for k in range(5) for v in [D[k],*(cost[k]/M),b[k,0]/M]])
            f.flush()
            print(n,values.round(3),D.round(5),full*fac,round(time.time()-start,1),flush=True)
