"""DY0. Pure Python. Run with -B, OMP_NUM_THREADS=1."""
import os
os.environ["OMP_NUM_THREADS"] = "1"
from math import log, exp, prod
from random import Random
from array import array

def sieve(n):
    sp = array('I', [0]) * (n+1)
    mu = array('b', [1]) * (n+1)
    li = array('b', [1]) * (n+1)
    ps = []
    for i in range(2, n+1):
        if not sp[i]:
            ps.append(i)
            sp[i] = i
        j = i // sp[i]
        mu[i] = -mu[j] if j % sp[i] else 0
        li[i] = -li[j]
        for p in ps:
            if i*p > n or p > sp[i]:
                break
            sp[i*p] = p
    assert all(mu[i] == (li[i] if all(i%(j*j) for j in range(2,int(i**.5)+1)) else 0)
               for i in range(1,10001))
    return sp, mu, li, ps

def f(x):
    t = (0.5-x)*16-1
    if t <= 0: return 0.
    if t >= 1: return 0.5-x
    return (0.5-x)/(1+exp(min(700., 1/t-1/(1-t))))

def test(n):
    sp, mu, li, ps = sieve(n)
    L = log(n)
    S = 2*prod(1-1/(p-1)**2 for p in ps if p>2)*prod((p-1)/(p-2) for p in ps if p>2 and n%p==0)
    M = S*n/(2*L)
    w = array('d', [0.]) * (n+1)
    u, ind = w[:], w[:]
    rng = Random(n)
    for p in ps:
        w[p] = log(p)
        ind[p] = 2*rng.randrange(2)*w[p]
        q = n-p
        if p*2 == n: continue
        if q < p and w[q]:
            u[p] = 0. if u[q] else 2*w[p]
        else:
            u[p] = 2*rng.randrange(2)*w[p]
    names = ['P','U','ind','Sel','ref','P_ref','V0']
    b = [[0.]*n.bit_length() for _ in names]
    for m in range(2, n//2):
        r = n-m
        if not mu[r]: continue
        a = [w[m],u[m],ind[m],(1+li[m])*log(m),(1-li[m]*li[r])*log(m),
             w[m]*(1+li[r]), w[m] if not w[r] else 0.]
        divs = [1]
        z = r
        while z>1:
            p = sp[z]
            divs += [d*p for d in divs if (d*p)**16 < r**7]
            z //= p
        for d in divs:
            j = d.bit_length()-1
            v = mu[r]*mu[d]*f(log(d)/log(r))
            for row,x in zip(b,a): row[j] += v*x
    print(n, 'Y/M, D/M')
    for label,row in zip(names,b):
        print(label, round(2*row[0]/M,5), round(sum(map(abs,row))/M,5))
    assert abs(2*(b[6][0]-b[0][0])-sum(w[p] for p in ps if p<n//2 and w[n-p])) < 1.e-6
    h = int(n**.6)
    for label,a in zip(names, [w,u,ind]):
        pref = array('d', [0.]) * (n+1)
        for i in range(1,n+1):
            pref[i] = pref[i-1]+(a[i] if i%2 else 0.)
        R = sum(a[p]*a[n-p] for p in ps)
        total = sum(a[p]*(pref[max(0,n-2-p)]-pref[max(0,n-2*h-p-1)]) for p in ps if p>2)
        if label == 'U': assert R == 0
        print(label, 'R/(2n), mean/(2n)', round(R/(2*n),5),round(total/(2*n*h),5))

if __name__ == '__main__':
    for n in [65536,262144,510510,1048576]:
        test(n)
