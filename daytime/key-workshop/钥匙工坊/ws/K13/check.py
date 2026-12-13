"""K13, integer tests. Run Python -B check.py with OMP_NUM_THREADS=1."""
import os
os.environ["OMP_NUM_THREADS"] = "1"
from math import log, isqrt
from bisect import bisect_left
import numpy as np

def constants():
    f = lambda t: log(2-3*t)/(t*(1-t))
    h = 5/24/10**6
    c = h*sum(f(1/8+h*j) for j in range(10**6))
    print("C", c-h*f(1/8), c)
    for theta in (.495, .499, .5):
        a = log((8*theta-1)*(3*theta-1))/theta
        b = 2*c/theta
        print("theta,a,b,bias,margin", theta, a, b, (2*a-b)/(2*a+b), (.96*a-.52*b)/2)

def root(n, k):
    r = round(n**(1/k))
    while r**k < n:
        r += 1
    while (r-1)**k >= n:
        r -= 1
    return r

def test(k):
    base = 2**k
    targets = sorted([base+v for v in (-38,-2,0,2,38)] + [base//210*210])
    N = targets[-1]
    prime = np.ones(N+1, dtype=bool)
    prime[:2] = False
    for r in range(2, isqrt(N)+1):
        if prime[r]:
            prime[r*r::r] = False
    ps = np.flatnonzero(prime).astype(np.int32)
    omega = np.zeros(N+1, dtype=np.int8)
    # Count multiplicities of all primes <= sqrt(N), then one possible larger factor.
    rem = np.arange(N+1, dtype=np.int32)
    for r in ps[:bisect_left(ps, isqrt(N)+1)].tolist():
        j = r
        while j <= N:
            omega[j::j] += 1
            rem[j::j] //= r
            j *= r
    omega += rem > 1
    del rem
    assert np.array_equal(prime,omega==1)
    sign = 1-2*(omega%2)
    for n in targets:
        lo = root(n**7,8)
        if lo**8 == n**7:
            lo += 1
        z,y,v = [root(n,j) for j in (8,3,6)]
        p = ps[bisect_left(ps,lo):bisect_left(ps,n-lo+1)]
        m = n-p
        twoW = np.full(len(m),2,dtype=np.int8)
        rough = np.ones(len(m),bool)
        for r in ps[:bisect_left(ps,y)].tolist():
            if r<z:
                rough &= m%r != 0
            else:
                j=r
                while j<=n:
                    twoW -= (m%j==0)
                    j *= r
        twoW[~rough] = 0
        A2 = int(twoW.sum())
        X2 = int((twoW*sign[m]).sum())
        fake = A2+X2
        P = int(prime[m].sum())
        T = int(((omega[m]==3)&(twoW==1)).sum())
        assert A2-X2 <= 4*P+2*T
        # Generate each switched triple r*s*t once, s <= t.
        B = Y = t0 = 0
        for r in ps[bisect_left(ps,z):bisect_left(ps,y)].tolist():
            for i in range(bisect_left(ps,y),bisect_left(ps,isqrt((n-lo)//r)+1)):
                d = r*int(ps[i])
                ts = ps[max(i,bisect_left(ps,(lo+d-1)//d)):bisect_left(ps,(n-lo)//d+1)]
                x = n-d*ts
                for q in ps[:bisect_left(ps,v)]:
                    x = x[x%q!=0]
                B += len(x)
                Y += int(sign[x].sum())
                t0 += int(prime[x].sum())
        assert t0==T and 2*T <= B-Y and fake>0
        assert A2>B>0
        print(n, A2,X2,B,Y,P,T,"ratios",round(X2/A2,6),round(-Y/B,6),
              "pass",max(X2/A2,-Y/B)<.04, "budget",round((A2-B)/(A2+B),6))

if __name__ == "__main__":
    constants()
    for k in (20,22,24,26):
        test(k)
