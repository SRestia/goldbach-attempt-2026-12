"""Finite arithmetic checks for I11 and I12. No numerical result proves an asymptotic bound."""
from collections import Counter
from math import comb, gcd, lcm
from random import Random

rand=Random(112203)
count=Counter()

def chi(q,p):
    z=pow(q,(p-1)//2,p)
    return -1 if z==p-1 else z

def check_fibers(p,N,w):
    assert N%p
    inv=pow(N,-1,p)
    I=range(2,9)
    for x in range(1,p):
        for y in range(1,p):
            z=N*pow(x*y,-1,p)%p+w*p
            R=x*pow(y,-1,p)%p
            T=x*inv*((N-x*y*z)//p)%p
            S=x*pow(z,-1,p)%p
            assert S==x**3*pow(N*R,-1,p)%p
            vals={}
            for i in I:
                a,X=divmod(i*x,p)
                b,Y=divmod(i*y,p)
                Z=N*pow(X*Y,-1,p)%p+w*p
                c=(i*i*Z-z)//p
                assert i*i*Z==z+p*c
                assert 0<=c-(i*i-1)*w<i*i
                target=X*inv*((N-X*Y*Z)//p)%p
                assert target==(i*T-i*c*S+a+b*R)%p
                count['I48']+=1
                for j,(A,B,C,t) in vals.items():
                    if t!=target:continue
                    if c==C:
                        assert (z+p*c)%lcm(i,j)**2==0
                        count['same c collision']+=1
                    elif (c-C)%p:
                        result=((t-A-B*R)*pow(j,-1,p)-(t-a-b*R)*pow(i,-1,p))*pow(c-C,-1,p)%p
                        assert result==S
                        count['distinct c collision']+=1
                vals[i]=(a,b,c,target)
            i=rand.choice(I)
            u,v=rand.randint(-4,4),rand.randint(-4,4)
            X=i*x%p
            Y=y*pow(i,-1,p)%p
            a=i*x//p-u
            b=(-y*pow(p,-1,i))%i+v*i
            assert X+u*p==i*x-p*a and i*(Y+v*p)==y+p*b
            q=(N-(X+u*p)*(Y+v*p)*z)//p
            assert q*x*inv%p==(T+a*pow(i,-1,p)-b*R)%p
            assert chi(q,p)==chi(N*x,p)*chi(T+a*pow(i,-1,p)-b*R,p)
            count['I49']+=1

def check_hb(limit,k):
    divs=[[] for _ in range(limit+1)]
    for d in range(1,limit+1):
        for n in range(d,limit+1,d):divs[n].append(d)
    mu=[0]*(limit+1)
    mu[1]=1
    for n in range(2,limit+1):
        mu[n]=-sum(mu[d] for d in divs[n] if d<n)
    # Replace logarithm by Omega, making all identities exact over Z.
    om=[0]*(limit+1)
    for n in range(2,limit+1):om[n]=1+om[n//divs[n][1]]
    principal=[0]*(limit+1)
    for n in range(1,limit+1):principal[n]=sum(mu[d]*om[n//d] for d in divs[n])
    z=[mu[d] if d**k<=limit else 0 for d in range(limit+1)]
    hb=[0]*(limit+1)
    rest=om
    for j in range(1,k+1):
        v=[sum(z[d]*rest[n//d] for d in divs[n]) for n in range(limit+1)]
        for n in range(1,limit+1):hb[n]+=(-1)**(j-1)*comb(k,j)*v[n]
        rest=[sum(v[d] for d in divs[n]) for n in range(limit+1)]
    assert principal==hb
    count['HB k='+str(k)]+=limit

def check_wrap():
    for _ in range(20000):
        p=rand.choice((17,31,37,71,103,151))
        u=rand.randint(1,300)
        X,Y,Z=(rand.randint(1,p-1)+p*rand.randrange(5) for _ in range(3))
        b=rand.randint(-10000,10000)
        n=u*X*Y*Z
        N=n+p*rand.randint(-10000,10000)
        if not N%p:continue
        Np=(N+p*b)*pow(u,-1,p*p)%(p*p)
        assert X*Y*Z%p==Np%p
        assert chi((N-n)//p+b,p)==chi(u,p)*chi((Np-X*Y*Z)//p,p)
        count['I12 shift']+=1

def check_grouping():
    for run in range(12000):
        # Use t=3000, s=990 or 1020. Integer exponents make all comparisons exact.
        k=rand.randint(2,20)
        y=sorted(rand.sample(range(1,3000),k-1))
        x=sorted([b-a for a,b in zip([0]+y,y+[3000])],reverse=True)
        s=rand.choice((990,1020))
        if run%20==0:
            s=1020
            a,b=rand.randrange(980,1001),rand.randrange(992,1001)
            x=sorted([a,b,1001,3000-a-b-1001],reverse=True)
            if x[-1]<0:x=[1000,1000,1000]
        t=sum(x)
        if x[0]>t-s:
            count['free first']+=1
            continue
        if x[0]>=s:
            count['balanced first']+=1
            continue
        assert len(x)>=3
        if x[2]<=t-2*s:
            z=x[0]
            for a in x[2:]:
                z+=a
                if z>=s:break
            assert s<=z<=t-s
            count['balanced regrouped']+=1
        else:
            assert s>1000 and sum(x[3:])<6*s-2*t
            count['three free']+=1

for p in (17,31,53,73):
    for N,w in ((12345,0),(421134,2),(-15367,-3)):
        if N%p:check_fibers(p,N,w)
check_hb(20000,10)
check_hb(20000,4)
check_wrap()
check_grouping()
for k,v in sorted(count.items()):print(k,v)

