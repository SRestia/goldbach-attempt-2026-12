"""Small exact checks for I8. No asymptotic conclusion."""
from cmath import exp, pi
from collections import Counter
from math import gcd
from random import Random

rnd = Random(314159)

def factors(n):
    x = n
    i = 2
    while i * i <= x:
        if x % i == 0:
            j = 0
            while x % i == 0:
                j += 1
                x //= i
            yield (i,j)
        i += 1
    if x > 1:
        yield x,1

def leg(x,p):
    r=pow(x,(p-1)//2,p)
    return -1 if r==p-1 else r

def jac(x,a):
    z=1
    for p,j in factors(a):
        assert j==1
        z*=leg(x,p)
    return z

def quad(q,m,l,h,k):
    return q*(q-h*l)*(q-k*m)*(q-h*l-k*m)

def check(N,d,a):
    assert gcd(d,N)==1 and d%a==0
    w=d*a
    vcount=Counter()
    def em(z,mod): return exp(2j*pi*(z%mod)/mod)
    def b(m,l,h,k):
        assert (N-m*l)%d==0
        return jac(quad((N-m*l)//d,m,l,h,k),a)

    for j0 in range(12):
        h,k=rnd.choice((1,2,3,5,-3)),rnd.choice((1,-1,2,3,5))
        u,v=rnd.choice((0,1,-1,3,5,-15)),rnd.choice((0,1,-1,3,5,-15))
        direct=0j
        for m in range(w):
            if gcd(m,d)>1: continue
            for l in range(N*pow(m,-1,d)%d,w,d):
                val=b(m,l,h,k)
                assert val==b(m+w,l-w,h,k)
                direct+=val*em(u*m+v*l,w)
                vcount["pairs"]+=1
        product=1+0j
        for p,j in factors(d):
            pj=p**j
            mod=pj*p if a%p==0 else pj
            c=pow(w//mod,-1,mod)
            local=0j
            for m0 in range(pj):
                if m0%p==0:continue
                l0=N*pow(m0,-1,pj)%pj
                if a%p:
                    local+=em(c*(u*m0+v*l0),mod)
                    continue
                z=0j
                for i in range(p):
                    for t in range(p):
                        q=((N-m0*l0)//pj-l0*i-m0*t)*pow(d//pj,-1,p)%p
                        z+=leg(quad(q,m0,l0,h,k),p)*em(c*(u*i+v*t),p)
                if (u*m0-v*l0)%p:
                    assert abs(z)<1e-8
                    vcount["nonstationary"]+=1
                else:
                    vcount["stationary"]+=1
                local+=z*em(c*(u*m0+v*l0),mod)
            product*=local
        assert abs(product-direct)<1e-6, (N,d,a,h,k,u,v,product,direct)
        vcount["CRT"]+=1
    for _ in range(5):
        J=4
        M=rnd.randrange(2*d,4*d)
        T=rnd.randrange(2*d,4*d)
        A={m:rnd.randrange(-2,3) for m in range(M,2*M)}
        B={l:rnd.randrange(-2,3) for l in range(T,2*T)}
        direct=sum(A[m]*B[l]*jac((N-m*l)//d,a) for m in A for l in B if (N-m*l)%d==0)
        shifted=0
        for m in range(M-J*d,2*M):
            if gcd(m,d)>1:continue
            for l in range(T-J*d+(N*pow(m,-1,d)-T)%d,2*T,d):
                q=(N-m*l)//d
                K=[[jac(q-i*l-j*m,a) for j in range(J)] for i in range(J)]
                shifted+=sum(A.get(m+i*d,0)*B.get(l+j*d,0)*K[i][j] for i in range(J) for j in range(J))
                i,j,I,H=[rnd.randrange(J) for _ in range(4)]
                assert K[i][j]*K[I][j]*K[i][H]*K[I][H]==b(m+i*d,l+j*d,I-i,H-j)
                vcount["rectangles"]+=1
        assert shifted==J*J*direct
        vcount["shifted_sums"]+=1
    return vcount

total=Counter()
for d,a in [(3,3),(5,5),(9,3),(15,3),(15,5),(15,15),(21,21),(25,5),(45,15)]:
    total.update(check(2**12,d,a))
print('I8 tests passed')
for name,count in sorted(total.items()):
    print(name,count)

