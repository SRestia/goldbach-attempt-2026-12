"""Reproduce with OMP_NUM_THREADS=1 and python -B verify.py. No file I/O."""
import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
import math
import numpy as np

def factors(n):
    out = []
    for p in range(2, math.isqrt(n)+1):
        while n % p == 0:
            n //= p
            out.append(p)
    return out + ([n] if n > 1 else [])

def stencil():
    n = 1033984
    c = [1]
    for k in range(4):
        for _ in range(2):
            c = [a - 3**k*b for a,b in zip([0]+c,c+[0])]
    den = max(map(abs,c))
    m = [15*3**i for i in range(9)]
    for a in m:
        f = factors(n-a)
        assert len(set(f)) == len(f) >= 2 and min(f) > math.exp(.35*math.log(n)**.8)
        assert 2*a < n and len(set(factors(a))) >= 2
        print(n-a,f)
    print('numerators and denominator',c,den)
    for k in range(5):
        e = sum(x*a**k for a,x in zip(m,c))
        t = sum(i*x*a**k for i,(a,x) in enumerate(zip(m,c)))
        assert (e==t==0 if k<4 else e>0)
        print('k, den*E, den*log3 coefficient (log30 basis)',k,e,t)
    # RWB-type two common semiprime edges, swap complement labels.
    ed=[]
    for x in range(3,n//2,2):
        if math.gcd(x,n)>1: continue
        f=factors(x)
        if not (len(f)==2 and n**.3<f[0]<f[1]): continue
        g=factors(n-x)
        if len(g)==2 and n**.3<g[0]<g[1]:
            if ed and (math.gcd(x,ed[0])!=1 or math.gcd(n-x,n-ed[0])!=1): continue
            ed.append(x)
            if len(ed)==2:break
    x,y=ed
    print('RWB type', [(u,factors(u)) for u in (x,n-x,y,n-y)])
    # (x,N-x),(y,N-y) -> (x,y),(N-x,N-y)
    D0=(n-x-y)*math.log((n-x)*(n-y)/(x*y))
    raw=sum((v-(n-u))*math.log(2*u) for u,v in
            [(x,y),(y,x),(n-x,n-y),(n-y,n-x)])
    assert math.isclose(D0,raw) and D0>0
    print('D0',D0)
    # Zero the actual two B_1 entries of one original edge, holding all others.
    E0=-sum(math.prod(p-1 for p in factors(b))*((n-1)//b) for b in (x,n-x))
    assert E0<0
    print('R3 type E0',E0)
    # D5 exact E0 via sum_{j<=X} sigma_1(j) = sum_d d floor(X/d)
    p=np.ones(n,dtype=bool)
    p[:2]=False
    mu=np.ones(n,dtype=np.int64)
    for j in range(2,n):
        if p[j]:
            p[j*j::j]=False
            mu[j::j]*=-1
            mu[j*j::j*j]=0
    assert np.all(mu[1:][p[1:]]==-1)
    delta=mu[1:]-mu[:0:-1]
    cs=delta.cumsum()
    d=np.arange(1,n,dtype=np.int64)
    # sum_{d,k} d * cs[floor((n-1)/(dk))-1], grouped by dk
    sig=np.ones(n,dtype=np.int64)
    sig[1:]=1+d
    sig[1]=1
    for j in range(2,math.isqrt(n-1)+1):
        sig[j*j]+=j
        k=np.arange(j+1,(n-1)//j+1)
        sig[j*k]+=j+k
    print('D5 twice E0',int(sig[1:]@cs[(n-1)//d-1]))
    assert int(sig[1:]@cs[(n-1)//d-1])!=0

def run(n):
    L=math.log(n)
    p=np.ones(n,dtype=bool)
    p[:2]=False
    f=np.ones(n)
    g=np.ones(n)
    mu=np.ones(n,dtype=np.int8)
    for j in range(2,n):
        if p[j]:
            p[j*j::j]=False
            t=math.log(j)/L
            f[j::j]*=-math.expm1(-t)
            g[j::j]*=-math.expm1(-2*t)
            mu[j::j]*=-1
            mu[j*j::j*j]=0
    primes=np.flatnonzero(p)
    sg=2*math.prod(1-1./(int(q)-1)**2 for q in primes[1:])
    sg*=math.prod((int(q)-1)/(int(q)-2) for q in primes[1:] if n%q==0)
    M=sg*n/(2*L)
    rng=np.random.default_rng(62+n)
    u=np.zeros(n,dtype=np.int8)
    u[p]=2*rng.integers(2,size=len(primes))
    l=primes[primes<n//2]
    r=n-l
    pp=p[r]
    u[r[pp]]=2-u[l[pp]]
    u[n//2]=0
    assert not np.any(u[1:]*u[:0:-1])
    rand=np.zeros_like(u)
    rand[p]=2*rng.integers(2,size=len(primes))
    v=np.ones_like(u)
    v[primes[p[n-primes]]]=0
    w=np.log(l)
    h=2.5*f[r]-g[r]
    # prime powers may have positive h
    power=np.zeros(n,dtype=bool)
    for q in primes:
        a=int(q)**2
        if a>=n: break
        while a<n:
            power[a]=True
            a*=int(q)
    assert np.all(h[~(pp|power[r])]<0)
    # D0 with source-only changes, alpha=1. Sum over all multiples by closed formula.
    a=primes
    k=(n-1)//a
    mult=(k*n-a*(k*(k+1)//2))*np.log(a)
    print('N',n,'pairs',int(pp.sum()),'M',M,'power/M', w[power[r]]@h[power[r]]/M)
    print('model, D0/N^2, bare source X/M, both X/M')
    for name,c in [('true',np.ones_like(u)),('U',u),('half',rand),('V',v),('1+lambda',np.zeros_like(u))]:
        print(name,*(f'{float(x):.9g}' for x in (mult@(c[a]-1)/n**2, (w*c[l])@h/M,(w*c[l]*c[r])@h/M)))
    print('prime/M, rest/M',w[pp]@h[pp]/M,w[~(pp|power[r])]@h[~(pp|power[r])]/M)
    # independent integer check of the two reconstruction identities at small n
    for b in (1,2,15,30,1001,4096,10000):
        assert sum(int(mu[i]) for i in range(1,b+1) if b%i==0)==int(b==1)
        assert sum(sum(int(mu[j])*(i//j) for j in range(1,i+1) if i%j==0)
                   for i in range(1,b+1) if b%i==0)==b

if __name__=='__main__':
    stencil()
    for n in (1033984,2**20,2**22):
        run(n)

