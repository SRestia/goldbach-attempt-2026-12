"""Run D:/anaconda/python.exe -B audit.py from RW08. All bounds use integer arithmetic."""
import os
for key in ("OMP_NUM_THREADS","MKL_NUM_THREADS","OPENBLAS_NUM_THREADS"):
    os.environ[key]="1"
import csv, math, random
from fractions import Fraction as Q
from math import comb, isqrt
from pathlib import Path
import numpy as np

S=10**110
def ceil(a,b):
    return -(-a//b)
def primes(y):
    t=bytearray(b'\1')*(y+1)
    for p in range(2,isqrt(y)+1):
        if t[p]:
            t[p*p::p]=bytes((y-p*p)//p+1)
    return [p for p in range(2,y+1) if t[p]]
def hist(n,capacity):
    ps=primes(isqrt(n))
    fac=[]
    r=n
    for p in ps:
        if r%p==0:
            fac.append(p)
            while r%p==0:
                r//=p
    if r>1:
        fac.append(r)
    h=n
    for p in fac:
        h=h//p*(p-1)
    ps=[p for p in ps if n%p]
    counts=np.zeros((16,16),dtype=np.int64)
    eligible=0
    def sieve(a,b):
        c=np.zeros(b-a,dtype=np.uint8)
        if capacity:
            z=np.zeros(b-a,dtype=np.int64)
            prod=np.zeros_like(z)
        for p in ps:
            sec=slice((p//2-a)%p,None,p)
            c[sec]+=1
            if capacity:
                prod[sec]=z[sec]*p
                z[sec]=p
        for p in fac[1:]:
            c[(p//2-a)%p::p]=15
        return c,prod if capacity else None
    # m=2*i+1<n/2, r=2*(n//2-i-1)+1
    step=2**22
    for a in range(1,n//4,step):
        b=min(a+step,n//4)
        x,d=sieve(a,b)
        y,e=sieve(n//2-b,n//2-a)
        y=y[::-1]
        assert np.all((x==15)==(y==15))
        if capacity:
            eligible+=2*int(np.sum((x>=3)&(y>=3)&(x!=15)&(d*e[::-1]>n)))
        counts+=np.bincount(x*16+y,minlength=256).reshape(16,16)
    counts[15,15]=0
    counts=counts+counts.T
    assert counts.sum()==h-2
    l=int(np.where(counts.sum(axis=0)>0)[0][-1])+1
    return counts[:l,:l],ps,eligible

def tables(n,t,cap):
    yield 'true',t
    if n not in controls:
        return
    rng=random.Random(n)
    # One endpoint of each pair, and independently half of the other large primes.
    v=t.copy()
    v[0,0]=0
    for i in range(1,len(t)):
        v[0,i]=v[i,0]=2*rng.getrandbits(int(t[0,i])).bit_count()
    yield 'Uraw',v
    delta=v.sum(1)-t.sum(1)
    v=v.copy()
    v[:,1]-=delta
    v[1,:]-=delta
    v[1,1]+=delta.sum()
    assert np.array_equal(t.sum(1),v.sum(1))
    yield 'Ufix',v
    for offset in (0,1):
        a=np.zeros(len(t),dtype=np.int64)
        a[offset:offset+3]=[1,-2,1]
        diff=np.outer(a,a)
        k=int(t[0,0]) if offset==0 else min(cap,int((t[diff>0]//diff[diff>0]).min())//2*2)
        v=t-k*diff
        assert v.min()>=0 and np.array_equal(t.sum(1),v.sum(1))
        assert np.array_equal(t@np.arange(len(t)),v@np.arange(len(t)))
        yield ('erase' if offset==0 else 'eta')+str(k),v
    if n==10**6:
        a=np.zeros(len(t),dtype=np.int64)
        a[1:3]=[1,-1]
        v=t+30000*np.outer(a,a)
        assert v.min()>=0
        yield 'plus30k',v

def product(ps,x):
    return Q(math.prod(p*x.denominator+x.numerator for p in ps),
             math.prod(p*x.denominator for p in ps))
def inverse(ps,D):
    lo,hi=[S]+[0]*(D-1),[S]+[0]*(D-1)
    for p in ps:
        for i in range(1,D):
            lo[i]+=lo[i-1]//p
            hi[i]+=ceil(hi[i-1],p)
    return lo,hi
def interval(q,t=10):
    k=10**t
    return (q.numerator*k//q.denominator,ceil(q.numerator*k,q.denominator))

def check(n,ps,items):
    rho=Q(29,20)
    radius=Q(13,10)
    pp,p2,p1=(product(ps,x) for x in (-rho,-2*rho,Q(-1)))
    b=sum((Q(1,p-1) for p in ps),Q(0))
    a=sum((Q(1,p) for p in ps),Q(0))
    sq=sum((Q(1,p*p) for p in ps),Q(0))
    vmax=0
    for name,t in items:
        h=int(t.sum())
        m=list(map(int,t.sum(1)))
        powers=[(1+rho)**i for i in range(len(t))]
        absA=sum(abs(int(t[i,j]))*powers[i]*powers[j] for i,j in np.ndindex(t.shape))/h
        absM=sum(abs(u)*v for u,v in zip(m,powers))/h
        vmax=max(vmax,absA/p2+(absM/pp)**2)
    # Round the norm majorant up to a whole number.
    V=ceil(vmax.numerator,vmax.denominator)
    D=10
    while V*(radius/rho)**D>Q(1,10**5) or V/rho**D>Q(1,10**14):
        D+=1
    lo,hi=inverse(ps,D)
    choose=[[comb(d,j) for j in range(d+1)] for d in range(D)]
    for name,t in items:
        h=int(t.sum())
        m=list(map(int,t.sum(1)))
        assert np.array_equal(t,t.T) and h>0 and m[0]>0
        g=Q(m[0],h)/p1
        ex=Q(sum(i*c for i,c in enumerate(m)),h)
        xy=Q(sum(int(t[i,j])*i*j for i,j in np.ndindex(t.shape)),h)
        T=g*(Q(sum(i*int(t[i,0]) for i in range(len(m))),m[0])-b-ex+a)
        edge=2*T+xy-ex*ex+sq
        ent=[]
        for i,j in np.ndindex(t.shape):
            z=sum(int(t[k,l])*comb(k,i)*comb(l,j)
                  for k in range(i,len(t)) for l in range(j,len(t)))
            if z:
                ent.append((i,j,(-1)**(i+j)*z))
        # coefficients of A(-u,-v)/P(-u-v), scaled by h*S
        def cell(j,k):
            low=high=0
            for i,r,z in ent:
                if j<i or k<r:
                    continue
                d=j+k-i-r
                v=z*choose[d][j-i]
                low+=v*(lo[d] if v>0 else hi[d])
                high+=v*(hi[d] if v>0 else lo[d])
            return low,high
        f=[cell(i,0) for i in range(D)]
        den=(h*S)**2
        peaks=[Q(0),Q(0)]
        upper=[V*(radius/rho)**D]*2
        ij=[None,None]
        wl=wh=0
        for d in range(2,D):
            scale=radius**d/den
            for j in range(1,d//2+1):
                k=d-j
                l,u=cell(j,k)
                prods=[x*y for x in f[j] for y in f[k]]
                l,u=l*h*S-max(prods),u*h*S-min(prods)
                lb,ub=max(0,l,-u),max(u,-l)
                if (j,k)==(1,5):
                    c15=lb*scale
                    assert (ub-lb)*scale<Q(1,10**13)
                if j>=2:
                    wl+=lb*(1+(j!=k))
                    wh+=ub*(1+(j!=k))
                for i in range(1+int(j>=2)):
                    if lb*scale>peaks[i]:
                        peaks[i]=lb*scale
                        ij[i]=str(j)+'_'+str(k)
                    upper[i]=max(upper[i],ub*scale)
        w=Q(wl,den)
        assert Q(wh-wl,den)+V/rho**D<Q(1,10**13)
        assert all(u-l<Q(1,10**13) for u,l in zip(upper,peaks))
        vals=[g,edge,*peaks,w,c15,g*g-edge-w]
        # Each decimal in the CSV has absolute error < 2e-10.
        def dec(x):
            v=interval(x)[0]
            return ('-' if v<0 else '')+str(abs(v)//10**10)+'.'+str(abs(v)%10**10).zfill(10)
        yield [n,name,h,int(t[0,0]),int(t.min()),*map(dec,vals),*ij,D,V]

controls={18314,10**6,10**7,16777162}
if __name__=="__main__":
    with Path('../R2W08/scan.csv').open(encoding='utf-8-sig') as src:
        ns={int(row['n']) for row in csv.DictReader(src) if float(row['inner'])>.05}
    assert len(ns)==20
    with open('audit.csv','w',newline='',encoding='utf-8') as out:
        writer=csv.writer(out)
        writer.writerow('n model mass G mincell g E1 B1 B2 W abs_scaled_c15 margin peak1 peak2 D V'.split())
        for n in sorted(ns|controls|{2**a for a in range(26,31)}):
            t,ps,cap=hist(n,n in controls)
            for row in check(n,ps,list(tables(n,t,cap))):
                writer.writerow(row)
                print(*row,flush=True)
                out.flush()
