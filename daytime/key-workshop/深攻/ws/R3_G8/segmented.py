"""Independent odd-interval factorization, exact finite centering and Euler main term diagnostic."""
import os
os.environ['OMP_NUM_THREADS']='1'
os.environ['OPENBLAS_NUM_THREADS']='1'
import math, time, csv
import numpy as np
from numba import njit
from scipy.special import zeta

@njit
def block(lo,size,primes,h,k):
    hi=lo+2*(size-1)
    rem=np.arange(lo,hi+1,2,dtype=np.int64)
    x=np.full(size,1/h)
    y=np.full(size,1/k)
    for p in primes:
        if p*p>hi:break
        start=max((-lo)%p,p*p-lo)
        if start%2:start+=p
        u=1.-p**(-h)
        v=1.-p**(-k)
        for i in range(start//2,size,p):
            x[i]*=u
            y[i]*=v
            a=rem[i]//p
            while a%p==0:a//=p
            rem[i]=a
    for i in range(size):
        if rem[i]>1:
            x[i]*=1.-rem[i]**(-h)
            y[i]*=1.-rem[i]**(-k)
    return x,y,rem

@njit
def actual(n,primes):
    h=.25/math.log(n)
    k=.79/math.log(n)
    l=1
    r=n-1
    count=0
    mass=0.
    reps=0
    results=np.zeros(6)
    while l<r:
        size=min(65536,(r-l+2)//4)
        x,y,a=block(l,size,primes,h,k)
        u,v,b=block(r-2*(size-1),size,primes,h,k)
        for i in range(size):
            j=size-1-i
            m=l+2*i
            if (n&(n-1))!=0 and math.gcd(n,m)!=1:continue
            count+=2
            if m>1 and a[i]==m and b[j]==n-m:
                mass+=2*math.log(m)*math.log(n-m)
                reps+=2
            results[0]+=2*x[i]*u[j]
            results[1]+=2*(x[i]-1)*(u[j]-1)
            results[2]+=2*(x[i]+u[j])-2
            results[3]+=2*y[i]*v[j]
            results[4]+=2*(y[i]-1)*(v[j]-1)
            results[5]+=2*(y[i]+v[j])-2
        l+=2*size
        r-=2*size
    return count,reps,mass,results

def main():
    start=time.time()
    sieve=np.ones(10**7,dtype=bool)
    for p in range(2,3163):
        if sieve[p]:sieve[p*p::p]=False
    ps=np.flatnonzero(sieve)[3:]
    base=2*math.exp(np.log1p(-1./(ps-1)**2).sum())
    print('partial 2C2',base,flush=True)
    prior={int(r['N']):r for r in csv.DictReader(open('scan.csv')) if r['model']=='true'}
    cases=[104,128,166,210,982,2048,30030,510510,10**6,9699690,67897830,10**8,
           223092870,446185740]+[2**k for k in range(20,31)]
    with open('check.csv','w',newline='') as f:
        out=csv.writer(f)
        out.writerow('N units reps R Q25 D25 B25 E25 Q79 D79 B79 E79'.split())
        for n in sorted(cases):
            div=n%ps==0
            p=ps[div]
            s=1.3203236316937391479*np.prod((p-1)/(p-2))
            unit,rep,mass,items=actual(n,ps)
            assert unit==round(n*.5*np.prod(1-1./p))
            row=[n,unit,rep,mass/(n*s)]
            for j,t in enumerate((.25,.79)):
                a=t/math.log(n)
                w=ps**(-1-a)
                logE=-2*math.log(a*zeta(1+a,1)) + math.log(.5)-2*math.log1p(-2**(-1-a))
                logE+=np.log1p(-(w[~div]/(1-w[~div]))**2).sum()
                logE+=(np.log1p(-1/p)-2*np.log1p(-w[div])).sum()
                Q,D,B=items[3*j:3*j+3]/(s*n)
                assert abs(Q-D-B)<2e-9
                row.extend([Q,D,B,math.exp(logE)/s])
            if n in prior:
                ref=prior[n]
                assert int(ref['reps'])==rep
                for i,key in [(3,'R'),(4,'Q25'),(5,'D25'),(8,'Q79'),(9,'D79')]:
                    assert abs(float(ref[key])-row[i])<2e-9
            out.writerow(row)
            f.flush()
            print(n,round(time.time()-start,2),row[5],row[9],flush=True)

if __name__=='__main__':main()

