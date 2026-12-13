"""Independent block evaluation of r2_power.md sections 10-11.
Only memory arrays. Run D:/anaconda/python.exe -B -I r2_fft.py.
"""
import argparse
from math import log, isqrt
import numpy as np


def floor_power(x, a, b):
    y = round(x**(a/b))
    while (y+1)**b <= x**a:
        y += 1
    while y**b > x**a:
        y -= 1
    return y


def arith(X, Y, U, Q):
    prime = np.ones(X+1, dtype=bool)
    prime[:2] = False
    for p in range(2, isqrt(X)+1):
        if prime[p]:
            prime[p*p::p] = False
    primes = np.flatnonzero(prime)
    lam = np.zeros(X+1)
    lam[primes] = np.log(primes)
    mu = np.ones(U+1, np.int32)
    phi = np.arange(U+1, dtype=np.int32)
    least = np.full(U+1, X+1, dtype=np.int32)
    biggest = np.ones(U+1, np.int32)
    primes_u = primes[primes <= U]
    for p in primes_u:
        phi[p::p] -= phi[p::p]//p
        mu[p::p] *= -1
        mu[p*p::p*p] = 0
        low = least[p::p]
        np.minimum(low, p, out=low)
        biggest[p::p] = p
        z = int(p)**2
        while z <= X:
            lam[z] = lam[p]
            z *= int(p)
    assert U >= isqrt(X)
    # a1 and the coefficient of the constant-in-b term
    a1 = np.log(np.maximum(1, np.arange(U+1)))
    short = np.zeros(U+1)
    for e in np.flatnonzero(lam[:Y+1]):
        a1[e::e] -= lam[e]
        top = min(Y, U//e)
        short[e:e*(top+1):e] -= lam[e]*mu[1:top+1]
    short[:Q+1] = 0
    a1[:Y+1] = 0
    # R(n) from the divisor expansion of Ramanujan sums
    for d in range(1,Q+1):
        beta = d*np.sum(mu[d:Q+1:d]*mu[1:Q//d+1]/phi[d:Q+1:d])
        lam[d::d] -= beta
    # Each entry is (divisor, coefficient) or (prime, threshold, coefficient)
    first = [[] for _ in range(U+1)]
    second = [[] for _ in range(U+1)]
    small = [int(p) for p in primes_u if p <= Y]
    for q in small:
        for z in range(Y//q+1, min(U//q, Y//2)+1):
            if not mu[z]:
                continue
            t = q*z
            for d in range(2,Y//z+1):
                if mu[d] and U < t*int(biggest[d]) and biggest[d] < least[z]:
                    first[t].append((d, -int(mu[d]*mu[z])*log(q)))
    for k in range(2,Y+1):
        p = int(biggest[k])
        if not mu[k] or p*Y <= U:
            continue
        qs = [q for q in small if q*p > U]
        for d in range(Y//k+1, U//k+1):
            t, r = k*d, int(biggest[d])
            if t <= Y*r:
                for q in qs:
                    second[t].append((q,r,-int(mu[k])*log(q)))
    return lam, mu, least, a1, short, first, second


def get_row(X, t, arrays):
    _, mu, least, a1, short, first, second = arrays
    n = X//t
    w = mu[t]*a1[:n+1]+short[t]
    w[:2] = 0
    for d, c in first[t]:
        w[d::d] += c
    for q,r,c in second[t]:
        w[q::q] += c*(least[1:n//q+1]>=r)
    return w


def trial(X, fine):
    L, Y, Q = log(X), floor_power(X,2,5), floor_power(X,4,9)
    U = X//Y
    arr = arith(X,Y,U,Q)
    N = np.arange(X//2+2,X+1,2)
    R = arr[0]
    smallprimes = np.ones(X+1, dtype=bool)
    smallprimes[:3] = False
    smallprimes[4::2] = False
    for p in range(3,isqrt(X)+1,2):
        if smallprimes[p]:
            smallprimes[p*p::2*p] = False
    odd_primes = np.flatnonzero(smallprimes)
    singular = np.full(len(N), 2*np.prod(1-1.0/(odd_primes-1)**2))
    # N[i]/2=X/4+1+i
    for p in odd_primes[odd_primes<=X//2]:
        singular[(-X//4-1)%p::p] *= (p-1)/(p-2)
    del odd_primes,smallprimes
    Rhat = np.fft.rfft(R, 2*X)
    plans = ["2", "sqrt2"] + (["1.2"] if fine else [])
    vals = {a:np.zeros(len(N)) for a in plans}
    neg = {a:np.zeros(len(N)) for a in plans}
    linear = np.zeros(len(N))
    edges = {}
    for a in plans:
        v = [Y]
        j = 0
        while v[-1] < U:
            j += 1
            if a == "2":
                m = Y<<j
            elif a == "sqrt2":
                m = isqrt(Y*Y<<j)
            else:
                m = Y*6**j // 5**j
            v.append(min(U,m))
        edges[a] = set(v)
    partial = {a:np.zeros(len(N)) for a in plans}
    mass = {a:0. for a in plans}
    bounds = sorted(set.union(*edges.values()))
    maxerr = 0.
    for lo,hi in zip(bounds,bounds[1:]):
        kernel = np.zeros(X+1)
        for t in range(lo+1,hi+1):
            kernel[::t] += get_row(X,t,arr)
        h = np.fft.rfft(kernel,2*X)
        h *= Rhat
        conv = np.fft.irfft(h)[N]
        del h
        for j in (0,len(N)//2,len(N)-1):
            n = N[j]
            direct = np.dot(kernel[1:n],R[n-1:0:-1])
            maxerr = max(maxerr, abs(direct-conv[j])/n)
        del kernel
        linear += conv
        for a in plans:
            partial[a] += conv
            mass[a] += np.sum(1/np.arange(lo+1,hi+1))
            if hi in edges[a]:
                neg[a] += np.maximum(0.,-partial[a])
                vals[a] += (L/mass[a])*np.maximum(0., -partial[a]/N-mass[a]/L)**2
                mass[a] = 0.
                partial[a].fill(0.)
    assert maxerr < 1e-10
    assert np.all(vals["sqrt2"]+1e-12 >= vals["2"])
    if X == 65536:
        assert abs(np.sum(vals["2"]**3) - 0.0001804) < 1e-7
    print(f"X={X} Y={Y} U={U} Q={Q} direct_maxerr={maxerr:.3g}")
    for a in plans:
        d = vals[a]
        i = np.argmax(d)
        print(f"  {a:>5} blocks={len(edges[a])-1} cubic={np.sum(d**3):.10g}"
              f" peak={d[i]:.9g} N={N[i]} active={np.sum(d>1e-18)}/{len(d)}",flush=True)
        Z = neg[a]/(N*singular)
        peak = np.argmax(Z)
        assert np.all(neg[a]+X*1e-10 >= np.maximum(0,-linear))
        assert np.all(neg["2"] <= neg["sqrt2"]+X*1e-10)
        print(f"    plain m2={np.sum(Z**2):.9g} m4={np.sum(Z**4):.9g}"
              f" m6={np.sum(Z**6):.9g} max={Z[peak]:.9g} n={N[peak]}"
              f" unblocked={np.max(-linear/(N*singular)):.9g}",flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--powers",nargs="+",type=int,default=[14,16,18,20])
    parser.add_argument("--fine",action="store_true")
    args = parser.parse_args()
    for e in args.powers:
        trial(1<<e, args.fine)
