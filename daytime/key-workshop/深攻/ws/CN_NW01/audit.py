"""Independent checks. Run D:/anaconda/python.exe -B audit.py."""
import os
os.environ["OMP_NUM_THREADS"] = "1"
import math
import random
import numpy as np

def sieve(n):
    prime = np.ones(n, bool)
    prime[:2] = False
    mu = np.ones(n, np.int64)
    li = mu.copy()
    L = np.zeros(n)
    for p in range(2, n):
        if not prime[p]:
            continue
        prime[2*p::p] = False
        mu[p::p] *= -1
        mu[p*p::p*p] = 0
        k = p
        while k < n:
            li[k::k] *= -1
            L[k] = math.log(p)
            k *= p
    return prime, mu, li, L

def trunc(n, mu, log, k, g):
    out = np.zeros(n)
    for d in range(1, n//k+1):
        if mu[d]:
            val = log[1:(n-1)//d+1] if g else math.log(n/(k*d))
            out[d::d] += mu[d]*val
    return out

def conv(w):
    v = np.zeros(len(w))
    for d in np.flatnonzero(w):
        v[d::d] += w[d]
    return v

def pair(w):
    return np.sum(w[1:]*w[:0:-1])

def audit(n, verbose):
    P, mu, li, L = sieve(n)
    m = np.arange(n)
    log = np.log(np.maximum(m, 1))
    g = trunc(n, mu, log, 3, True)
    h = trunc(n, mu, log, 2, False)
    T = (m%2 == 0) & (3*m > 2*n)
    E = T * mu[m//2]
    assert np.max(abs(L-g-E*log[2])) < 1e-10
    F = (m*2>n)*mu*(math.log(n/2)-log)
    F[1] = -math.log(n/2)
    assert np.max(abs(L-h-F)) < 1e-10
    J = sum(int(E[n-2**j]) for j in range(1,n.bit_length()) if 2**j<n)
    assert abs(pair(L)-pair(g)-2*log[2]**2*J) < 1e-7
    sq = lambda x: np.sum(x*x)/n
    print(n, int(E@E), J, '%.8f %.8f %.8f'%(sq(L-g),pair(L)-pair(g),sq(L-h)))
    if not verbose:
        return
    print('Phi flow', [round(sq(L-trunc(n,mu,log,k,False)),7) for k in [2,4,8,16,32,64]])
    g4 = trunc(n, mu, log, 4, True)
    rng = random.Random(n)
    W = P*log
    U, V, H = W.copy(), W.copy(), W.copy()
    for p in np.flatnonzero(P):
        H[p] *= 2*rng.randrange(2)
        if P[n-p]:
            if 2*p == n:
                U[p] = V[p] = 0
            if 2*p < n:
                c = 2*rng.randrange(2)
                U[p] = V[p] = W[p]*c
                U[n-p] = V[n-p] = W[n-p]*(2-c)
        else:
            U[p] *= 2*rng.randrange(2)
    sel = (1+li).astype(float)
    sel[0] = 0
    refl = W*(1-li*li[-m])
    star = L.copy()
    for p in np.flatnonzero(P & (2*m>n) & (L[-m]==0)):
        star[p] *= 2*rng.randrange(2)
    assert pair(V)==pair(U)==pair(refl)==0
    assert abs(pair(star)-pair(L))<1e-8
    assert np.max(abs(conv(L)-log)) < 1e-10
    print("weight R/n Phi2 g3 g4 Psi (total-logtotal)/n")
    for name,w in [('Lambda',L),('P',W),('Urand',U),('half',H),('V',V),('Sel',sel),
                   ('Sel0',sel*(m>1)),('Refl',refl),('star',star)]:
        v=conv(w)
        print(name, ' '.join('%.7f'%x for x in
            [pair(w)/n,sq(w-h),sq(w-g),sq(w-g4),sq(v-log),(pair(v)-pair(log))/n]))
    print('logtotal %.7f'%pair(log))

def stretch():
    # Small, explicit dilation example. One exact identity for each sign.
    for p in range(7,100):
        for q in range(p+1,150):
            n=2*(p+q)
            P,mu,li,L=sieve(n)
            if not (P[p] and P[q] and L[n-p]==L[n-q]==0 and n%p and n%q):
                continue
            if [(a,b) for a in range(1,n//p+1) for b in range(1,n//q+1)
                    if a*p+b*q==n] != [(2,2)]:
                continue
            ds=[]
            for s in [1,-1]:
                w=L.copy()
                w[[p,q]]*=1+s
                assert pair(w)==pair(L)
                ds.append(pair(conv(w))-pair(conv(L)))
            assert abs(sum(ds)-4*L[p]*L[q])<1e-8
            print('dilation p q n change+ change- R', p,q,n,*ds,pair(L))
            return

def flow_limit(k):
    _, mu, _, _ = sieve(k+1)
    terms = []
    for a in range(1,k):
        for b in range(1,k):
            h = math.lcm(a,b)
            r,s = h//a,h//b
            if not mu[r]*mu[s]:
                continue
            rho = 6/math.pi**2/h*mu[r]*mu[s]
            for p in range(2,k+1):
                if (r*s)%p == 0 and all(p%i for i in range(2,p)):
                    rho *= p/(p+1)
            def I(x):
                u,v = math.log(k*x/a),math.log(k*x/b)
                return x*(u*v-u-v+2)
            terms.append(rho*(I(1)-I(max(a,b)/k)))
    return math.fsum(terms)

if __name__ == '__main__':
    for n in [2000,6000,*range(20000,20012,2),50000]:
        audit(n,n in (20000,50000))
    stretch()
    print("fixed k limits", [(k,flow_limit(k)) for k in [2,4,8,15,16,32,64]])
