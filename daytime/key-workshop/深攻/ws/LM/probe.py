"""LM finite diagnostics. Run with -B. Writes only to stdout."""
import os
for key in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","NUMEXPR_NUM_THREADS"):
    os.environ[key] = "1"
import numpy as np
from math import isqrt, log, exp

cases = (10_000_000, 16_777_216, 20_000_000, 30_030_000)
top = max(cases)
prime = np.ones(top+1, bool)
prime[:2] = False
for q in range(2, isqrt(top)+1):
    if prime[q]:
        prime[q*q::q] = False
ps = np.flatnonzero(prime)
mu = np.ones(top+1, np.int8)
mu[0] = 0
# For primes > sqrt(top), their sets of multiples are disjoint.
for q in ps[ps <= isqrt(top)]:
    mu[q::q] *= -1
    mu[q*q::q*q] = 0
for k in range(1, isqrt(top)+1):
    mu[k*ps[ps.searchsorted(isqrt(top)+1):ps.searchsorted(top//k+1)]] *= -1
assert (mu[ps] == -1).all()

def f(t,h):
    s = t/h-1
    y = np.where(s >= 1, t, 0.)
    ix = np.flatnonzero((s>0)&(s<1))
    u = s[ix]
    y[ix] = t[ix]/(1+np.exp(np.clip(1/u-1/(1-u),-700,700)))
    return y

def probe(n,h=1/16):
    L = log(n)
    z = int(exp(.35*L**.8))
    counts = np.zeros(n+1,np.int8)
    for q in ps[ps<=z]:
        counts[q::q] += 1
    small = counts>0
    primes = ps[ps<n]
    odd = primes[1:]
    M = n/L*np.prod(1-1./(odd-1.)**2)*np.prod((odd[n%odd==0]-1.)/(odd[n%odd==0]-2.))
    p = primes[2*primes<n]
    p = p[mu[n-p]!=0]
    r = n-p
    rough = ~small[r]
    w = np.log(p)
    pos = np.full(n+1,-1,np.int32)
    pos[r] = np.arange(len(p),dtype=np.int32)
    W = [w]
    C = [np.ones(len(p),np.int8)]
    rng = np.random.default_rng(n)
    for forced in (True,False):
        sign = np.zeros(n+1,np.int8)
        sign[primes] = 2*rng.integers(0,2,len(primes),dtype=np.int8)-1
        if forced:
            left = p[prime[r]]
            sign[n-left] = -sign[left]
            sign[n//2] = -1
        chi = np.ones(n+1,np.int8)
        neg = primes[sign[primes]<0]
        j = neg.searchsorted(isqrt(n)+1)
        for q in neg[:j]:
            chi[q::q] *= -1
        for k in range(1,isqrt(n)+1):
            chi[k*neg[j:neg.searchsorted(n//k+1)]] *= -1
        W.append(w*(1+sign[p]))
        C.append(1+chi[r])  # used only on squarefree arguments
    W = np.array(W)
    C = np.array(C)
    twist = W*(1-C*(1-mu[r]))
    lr = np.log(r)
    D = np.zeros((n.bit_length(),3))
    R = np.zeros_like(D)
    H = np.zeros(len(p))
    G = np.zeros_like(H)
    hit = np.zeros_like(H)
    extract = 0.
    mass = 0.
    for d in range(1,isqrt(n)+1):
        if not mu[d]:
            continue
        i = pos[max(d+1,n//(2*d)+1)*d:n:d]
        i = i[i>=0]
        if not len(i):
            continue
        b = r[i]//d
        assert np.array_equal(mu[d]*mu[r[i]],mu[b])
        t = .5-log(d)/lr[i]
        y = f(t,h)
        G[i] += (mu[d]-mu[b])*(t-y)
        if not y.any():
            continue
        v = mu[d]*y
        H[i] += v
        hit[i] += v*small[b]
        # Re-evaluate the signed marked sum via b=q*k, assigning each
        # of the eligible primes weight 1/(1+omega(k)).
        for q in ps[ps<=z]:
            ix = np.flatnonzero(b%q==0)
            k = b[ix]//q
            assert np.array_equal(-mu[k],mu[b[ix]])
            extract -= w[i[ix]]@(y[ix]*mu[k]/(1+counts[k]))
        j = d.bit_length()-1
        D[j] += twist[:,i]@v
        R[j] += twist[:,i]@(v*rough[i])
        mass += w[i]@(y*rough[i])
    assert np.max(abs(prime[r].astype(float)-(1-mu[r])*H-G))<1.e-11
    P = (W*C)@prime[r]
    O = W@H
    E = (W*C)@abs(G)
    assert P[1]==0 and np.allclose(O-D.sum(axis=0)+(W*C)@G,P,rtol=0,atol=1.e-6)
    assert np.allclose(R.sum(axis=0),twist@(H*rough),rtol=0,atol=1.e-6)
    assert abs(twist[0]@hit-extract)<1.e-6
    print(n,z,'M',round(M,2),'rough abs/M',round(mass/M,5),
          'Hsmall/M',round((w@(abs(H)*~rough))/M,5),flush=True)
    print('true,U,iid; rows O E P D R D_hit_signed D_miss_signed R0 Rrest / M')
    print(np.round(np.array([O,E,P,abs(D).sum(0),abs(R).sum(0),
                            twist@hit,twist@(H-hit),R[0],abs(R[1:]).sum(0)])/M,5),flush=True)
for N in cases:
    probe(N)
