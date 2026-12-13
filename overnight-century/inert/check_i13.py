"""I13 finite checks for arithmetic identities; independent of size bounds."""
from cmath import exp
from collections import Counter
from math import gcd,pi
from random import Random

rng=Random(1301)
cnt=Counter()

def part(d,j):
    z=1
    while (v:=gcd(d,j))>1:
        z*=v
        d//=v
    return z
def e(x,n):
    if n==1:return 1
    return exp(2j*pi*(x%n)/n)
def mu(n):
    sg=1
    p=2
    while p*p<=n:
        if n%p==0:
            n//=p
            sg=-sg
            if n%p==0:return 0
        p+=1
    return sg if n==1 else -sg
def units(n):
    return [b for b in range(n) if gcd(b,n)==1]
def divisors(n):
    return [d for d in range(1,n+1) if n%d==0]
def c(x,n):
    return sum(e(x*b,n) for b in units(n))
for _ in range(300000):
    N=rng.randint(1000,1000000)
    n=rng.randint(50,200)
    j=rng.randint(-50,50)
    d=rng.randint(500,10000)
    d1=d+j*n
    if gcd(n,N*d)!=1 or d1<1 or not j:continue
    d0=part(d,j)
    b=d//d0
    g=gcd(d0,j)
    l=j//g
    r=d1//g
    assert gcd(b,d0*r)==gcd(n,d0)==gcd(b,j)==1
    assert l*n==r-(d0//g)*b
    # Strip hN and compare the additive phase exactly, after multiplying by dn.
    left=pow(d,-1,n)*d
    right=1-l*pow(d0*r,-1,b)*d0*n-pow(b*n,-1,d0)*b*n
    assert (left-right)%(n*d)==0
    cnt['I59 gcd=%s'%(g>1)]+=1
    if d0>g:cnt['I59 higher power']+=1
for n in range(15,62):
    N=2*n+1
    f=[rng.randint(-10,10) for d in range(n*4)]
    R=5
    ds=divisors(n)
    projection=[sum(f[d]*sum(c(d-a,z) for z in ds if z<=R) for d in range(len(f)))/n for a in range(n)]
    true=[sum(f[a::n]) for a in range(n)]
    pl=sum(abs(true[a]-projection[a])**2 for a in range(n))
    pr=sum(abs(sum(f[d]*e(d*b,z) for d in range(len(f))))**2/n for z in ds if z>R for b in units(z))
    assert abs(pl-pr)<1e-7
    cnt['zero Fourier projection']+=1
    for z in ds:
        assert abs(sum(c(b-1,z) for b in units(z))-mu(z)**2)<1e-7
        cnt['Ramanujan main']+=1
        for h in [1,6,7,13,15,48]:
            co=Counter()
            for a in units(n):co[a%z]+=e(N*h*a,n)
            assert max(abs(v) for v in co.values())<=len(ds)*gcd(n,h)+1e-6
            cnt['Ramanujan nonzero bound']+=1
    # Exact finite Fourier inversion replaces Poisson by an arbitrary periodic weight.
    w=[rng.random() for u in range(n)]
    wt=[sum(w[u]*e(-u*h,n) for u in range(n)) for h in range(n)]
    left=sum(w[u]*abs(true[N*pow(u,-1,n)%n]-projection[N*pow(u,-1,n)%n])**2 for u in units(n))
    right=sum(wt[h]/n*sum(e(N*h*pow(a,-1,n),n)*abs(true[a]-projection[a])**2 for a in units(n)) for h in range(n))
    assert abs(left-right)<1e-7
    cnt['inverse residue expansion']+=1
for k in sorted(cnt):print(k,cnt[k])

