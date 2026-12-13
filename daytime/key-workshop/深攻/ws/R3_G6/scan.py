import os
for key in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','NUMBA_NUM_THREADS'):
    os.environ[key]='1'
import numpy as np
import math, csv, time
from numba import njit

@njit
def sieve(limit):
    sp=np.zeros(limit+1,np.int32)
    for p in range(2,int(limit**.5)+1):
        if sp[p]==0:
            for k in range(p*p,limit+1,p):
                if sp[k]==0: sp[k]=p
    return sp

@njit
def cut(t):
    u=(.5-t)/.02-1
    if u<=0: return 0.
    if u>=1: return .5-t
    b=math.exp(-1/u)
    return (.5-t)*b/(b+math.exp(-1/(1-u)))

@njit
def build(N,sp,z):
    # One sparse column per odd m. Index m//2. sp==0 at primes >=2.
    C=N//4+1
    loc=np.zeros(C+1,np.int32)
    probe=np.zeros(C,np.int8)
    val=np.zeros(C*3)
    jj=np.zeros(C*3,np.int8)
    fac=np.zeros(16,np.int64)
    H=np.zeros(24)
    k=0
    for i in range(C):
        loc[i]=k
        r=N-2*i-1
        if r<=N//2: continue
        p=sp[r]
        if p==0: probe[i]=-1
        elif sp[r//p]==0 and p**3<=r and math.log(p)/math.log(r)>=1/(1+2*math.e):
            probe[i]=1
        if 0<p<=z: continue
        x=r
        nf=0
        while x>1:
            b=sp[x]
            if b==0: b=x
            x//=b
            if x%b==0: break
            fac[nf]=b
            nf+=1
        if x>1: continue
        H[0]=.5
        last=0
        for bits in range(1,(1<<nf)):
            d=1
            s=1
            for j in range(nf):
                if (bits>>j)&1:
                    d*=fac[j]
                    s=-s
            if d*d<r:
                j=0
                while 2**(j+1)<=d: j+=1
                last=max(last,j)
                H[j]+=s*cut(math.log(d)/math.log(r))
        for j in range(last+1):
            if H[j]!=0:
                assert k<len(val)
                val[k]=H[j]*(1-2*(nf%2))
                jj[k]=j
                k+=1
                H[j]=0
    loc[C]=k
    return loc,val,jj,probe

@njit
def moments(N,q0,q1,qp,loc,val,jj,probe,coin):
    full=np.zeros(4)
    test=np.zeros(4)
    H=np.zeros((3,24))
    cap=N//2-1
    q=q0
    while q<=q1:
        for n in range(q+1,min(2*q,cap//3)+1,2):
            maxj=-1
            diag=0.
            for m in range(n*3,cap+1,2*n):
                i=m//2
                for k in range(loc[i],loc[i+1]):
                    j=jj[k]
                    maxj=max(j,maxj)
                    v=val[k]
                    diag+=v*v
                    H[0,j]+=v
                    H[1,j]+=abs(v)
                    H[2,j]+=coin[i]*v
            full[0]+=q*diag
            for j in range(maxj+1):
                for b in range(3):
                    full[b+1]+=q*H[b,j]*H[b,j]
                    H[b,j]=0
        q*=2
    for n in range(qp+1,2*qp+1):
        if n%2==0: continue
        sig=ab=rd=0
        for m in range(3*n,cap+1,2*n):
            i=m//2
            sig+=probe[i]
            ab+=abs(probe[i])
            rd+=probe[i]*coin[i]
        test[0]+=ab
        test[1]+=sig*sig
        test[2]+=ab*ab
        test[3]+=rd*rd
    return full,test*(qp/4.)

def run(N,sp):
    L=math.log(N)
    z=math.exp(.35*L**.8)
    y=math.exp(L/(30000*math.log(L)))
    assert y<2 and z>=2
    q0=2**int(math.log2(N**.49))
    q1=2**int(math.log2(N/(2*y)))
    qp=math.isqrt(math.isqrt(N**3))
    arrays=build(N,sp,z)
    coin=np.random.default_rng(N).integers(0,2,len(arrays[-1]),dtype=np.int8)*2-1
    full,test=moments(N,q0,q1,qp,*arrays,coin)
    return [N,q0,q1,qp,z,y]+[x for vec in (full,test) for x in vec]

def check(N,sp):
    data=run(N,sp)
    _,q0,q1,qp,z,y=data[:6]
    full=np.zeros(4)
    test=np.zeros(4)
    coin=np.random.default_rng(N).integers(0,2,N//4+1,dtype=np.int8)*2-1
    def factors(x):
        ps=[]
        d=2
        while d*d<=x:
            while x%d==0:
                ps.append(d)
                x//=d
            d+=1
        if x>1: ps.append(x)
        return ps
    for n in range(q0+1,2*q1+1):
        q=2**((n-1).bit_length()-1)
        H=np.zeros((24,3))
        P=np.zeros(3)
        for m in range(2*n,N//2,n):
            r=N-m
            ps=factors(r)
            sign=coin[m//2] if m%2 else 1
            if qp<n<=2*qp:
                v=-.5 if len(ps)==1 else (.5 if len(ps)==2 and ps[0]**3<=r and math.log(ps[0])/math.log(r)>=1/(1+2*math.e) else 0.)
                test[0]+=qp*v*v
                P+=[v,abs(v),sign*v]
            if ps[0]<=z or len(set(ps))!=len(ps): continue
            row=np.zeros(24)
            for d in range(1,math.isqrt(r)+1):
                if r%d==0:
                    row[d.bit_length()-1]+=(-1)**(len(ps)+len(factors(d)))*cut(math.log(d)/math.log(r))
            full[0]+=q*(row@row)
            H+=np.stack([row,abs(row),sign*row],axis=1)
        full[1:]+=q*(H*H).sum(axis=0)
        test[1:]+=qp*P*P
    np.testing.assert_allclose(data[6:],np.r_[full,test],rtol=1e-10)

if __name__=='__main__':
    t=time.time()
    specials={2**k for k in range(16,26)}
    for d in [30,210,2310,30030,510510,9699690]:
        for k in range(16,26):
            if d<=2**k: specials.add(d*((2**k)//d))
        specials.update(d*j for j in range(1,13) if 65536<=d*j<=2**25)
    pool=set(range(65536,67536,2))|specials
    rng=np.random.default_rng(20261212)
    for k in range(16,25):
        pool.update(int(x)*2 for x in rng.integers(2**(k-1),2**k,size=max(4,2**(24-k))))
    sp=sieve(max(pool))
    for n in [8192,10010,30030,65536,65538]: check(n,sp)
    print('verified 5 direct sums',len(pool),sum(pool),flush=True)
    with open('scan.csv','w',newline='') as out:
        w=csv.writer(out)
        w.writerow(['N','q0','q1','qp','z','y']+[a+b for a in ['F','P'] for b in ['diag','true','abs','rand']])
        for i,N in enumerate(sorted(pool)):
            w.writerow(run(N,sp))
            if i%100==0 or N>4000000:
                out.flush()
                print(i,N,round(time.time()-t,2),flush=True)
