"""D:/anaconda/python.exe -B rows.py start end repetitions(even) output.csv"""
import os
for key in ('OMP_NUM_THREADS','MKL_NUM_THREADS','OPENBLAS_NUM_THREADS','NUMBA_NUM_THREADS'):
    os.environ[key]='1'
import numpy as np
from numba import njit
import math, sys, time, csv

@njit
def sieve(n):
    mu=np.ones(n+1,np.int8)
    s=np.ones(n+1,np.int16)
    prime=np.ones(n+1,np.bool_)
    prime[:2]=False
    mu[0]=0
    for p in range(2,n+1):
        if not prime[p]: continue
        for i in range(2*p,n+1,p): prime[i]=False
        for i in range(p,n+1,p):
            mu[i]=-mu[i]
            s[i]*=-2
        pp=p*p
        while pp<=n:
            for i in range(pp,n+1,pp):
                mu[i]=0
                s[i]=-s[i]
            pp*=p
    s[1]=2
    return mu,s,prime

@njit
def fill(c,mu,s,r):
    for i in range(1,len(mu)):
        t=mu[i]*math.log(r/i)
        for j in range(8): c[i,j]=t
        c[i,1]=s[i]

@njit
def change(c,mu,prime,sign,D,j):
    n=len(mu)-1
    for p in range(2,n):
        if not prime[p]: continue
        match=prime[n-p]
        if not match and p<=D: continue
        eps=sign[p]
        orient=-sign[n-p] if match and p>n-p else eps
        if match and n-p<=D: orient=-1
        lp=math.log(p)
        for k in range(1,n//p+1):
            if mu[k]==0: continue
            m=k*p
            d=lp*mu[k]
            if p>D:
                c[m,j]+=orient*d
                c[m,j+1]+=eps*d
            if match: c[m,j+2]+=orient*d

@njit
def inv(a,b):
    x,y=1,0
    while b:
        q=a//b
        a,b=b,a%b
        x,y=y,x-q*y
    return x

@njit
def segment(c,n,a,b,g,lo,hi,emin,t,v):
    u=a//g
    w=b//g
    end=min(hi,(n-b*(emin+1))//a)
    if end<=lo: return 0
    d=lo+1+((n//g)*inv(u,w)-lo-1)%w
    e=(n-a*d)//b
    count=(end-d)//w+1
    for i in range(count):
        for k in range(8):
            z=c[d,k]*c[e,k]
            t[k]+=z
            v[k]+=z*z
        d+=w
        e-=u
    return count

@njit
def record(out,box,a,b,m,n,t,v,count):
    if count==0: return
    group=0 if a==1 and b==1 else 1 if a==1 and b==2 else 2 if a==2 and b==1 else 3 if a==2 and b==2 else 4 if a==1 and b==3 else 5 if a==3 and b==1 else 6 if m<=16 else 7 if m<=256 else 8 if m<=4096 else 9 if m<=65536 else 10
    for j in range(8):
        scale=m/(float(n)*n)
        out[box,group,j,0]+=1
        out[box,group,j,1]+=count
        out[box,group,j,2]+=t[j]/n
        out[box,group,j,3]+=scale*t[j]*t[j]
        out[box,group,j,4]+=scale*v[j]
        out[box,group,j,5]+=scale*(t[j]*t[j]-v[j])

@njit
def rows(c,n,R,D):
    out=np.zeros((2,11,8,6))
    t=np.zeros(8)
    v=np.zeros(8)
    x=np.zeros(8)
    y=np.zeros(8)
    for a in range(1,n//(R+1)+1):
        for b in range(a,(n-a*(R+1))//(R+1)+1):
            g=math.gcd(a,b)
            if n%g: continue
            m=a//g*b
            t[:]=0.
            v[:]=0.
            cnt=segment(c,n,a,b,g,D,n,D,t,v)
            # mixed strip (d>D, R<e<=D), including transposed contributions
            for flip in range(1 if a==b else 2):
                A,B=(a,b) if flip==0 else (b,a)
                x[:]=0.
                y[:]=0.
                more=segment(c,n,B,A,g,R,D,D,x,y)
                record(out,1,B,A,m,n,x,y,more)
                for k in range(8):
                    x[k]+=t[k]
                    y[k]+=v[k]
                record(out,0,A,B,m,n,x,y,cnt+more)
    return out

@njit
def direct(c,n,R,D):
    check=np.zeros(8)
    for i in range(8):
        w=np.zeros(n)
        z=np.zeros(n)
        for a in range(1,n//(R+1)+1):
            for d in range(R+1,(n-1)//a+1):
                w[a*d]+=c[d,i]
                if d<=D: z[a*d]+=c[d,i]
        for m in range(1,n):
            check[i]+=(w[m]*w[n-m]-z[m]*z[n-m])/n
    return check

def run(j,reps,f):
    tic=time.time()
    n=1<<j
    r=n**.499
    R,D=int(r),int(n**.502)
    mu,s,prime=sieve(n)
    assert mu[:1000001].sum()==212
    c=np.zeros((n+1,8))
    for trial in range(0,reps,2):
        fill(c,mu,s,r)
        for i in range(2):
            sign=np.random.default_rng([n,trial+i]).integers(0,2,n+1,dtype=np.int8)*2-1
            change(c,mu,prime,sign,D,2+3*i)
        print(j,trial,'ready',time.time()-tic,flush=True)
        out=rows(c,n,R,D)
        if j<=21:
            assert np.allclose(direct(c,n,R,D),out[:,:,:,2].sum(axis=(0,1)),atol=1e-8,rtol=1e-9)
        for k,name in enumerate(['true','selberg']+['zero','ind','V']*2):
            if trial and k<2: continue
            for box in range(2):
                for b,group in enumerate(['11','12','21','22','13','31','rest16','17-256','257-4096','4097-65536','65537+']):
                    csv.writer(f).writerow([j,R,D,name,trial+int(k>=5),box+1,group,*out[box,b,k]])
        print(j,trial,'done',time.time()-tic,out[:,:,:,5].sum(axis=(0,1))-out[0,0,:,5],flush=True)
        f.flush()

if __name__=='__main__':
    start,end,reps=map(int,sys.argv[1:4])
    assert reps%2==0
    with open(sys.argv[4],'w',newline='') as f:
        csv.writer(f).writerow(['j','Rfloor','Dfloor','name','trial','box','group','rows','points','T_N','E','diag','O'])
        for j in range(start,end+1): run(j,reps,f)
