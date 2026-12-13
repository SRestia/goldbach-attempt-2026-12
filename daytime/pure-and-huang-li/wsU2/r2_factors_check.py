"""Logarithmic prime factor masses, corrected main term. No file output."""
from math import log
import numpy as np
import argparse


def data(X):
    P = np.zeros(X+1)
    mu = np.ones(X+1,dtype=np.int8)
    f = np.ones(X+1)
    sieve = np.ones(X+1,dtype=bool)
    for p in range(2,X+1):
        if sieve[p]:
            P[p] = log(p)
            sieve[2*p::p] = False
            mu[p::p] *= -1
            mu[p*p::p*p] = 0
            if p>2:
                f[p::p] *= (p-1)/(p-2)
    odd = np.flatnonzero(P)[1:]
    c = 2*np.prod(1-1./(odd-1)**2)
    f[::2] = 0.
    return P,mu,f,c


def coprime_prefix(w,mu,X):
    # For N=2d*j, n=d*i<N an odd multiple of d.
    # Sum odd i from 1 through 2j-1 and apply Mobius inversion.
    half = X//2
    ans = np.zeros(half+1)
    for d in range(1,min(half+1,512),2):
        if mu[d]:
            k = half//d
            ans[d::d] += int(mu[d])*np.cumsum(w[d:2*d*k:2*d])
    lo = 512
    while lo <= half:
        D = np.arange(lo+1,min(lo*2,half+1),2,dtype=np.int64)
        D = D[mu[D]!=0]
        if D.size:
            j = np.arange(1,half//lo+1,dtype=np.int64)
            index = D[:,None]*j[None,:]
            ok = (index<=half)&(index>half//2)
            row = 2*index-D[:,None]
            row[row>X] = 0
            vals = w[row].cumsum(axis=1)
            vals *= mu[D,None]
            np.add.at(ans,index[ok],vals[ok])
        lo *= 2
    return ans[half//2+1:]


def run(X):
    P,mu,f,c = data(X)
    primes = np.flatnonzero(P)
    N = np.arange(X//2+2,X+1,2)
    # Need the odd part for S(N) because f[even]=0 for the internal weights.
    oddpart = N.copy()
    while (oddpart%2==0).any():
        ix = oddpart%2==0
        oddpart[ix] //= 2
    S = c*f[oddpart]
    Phat = np.fft.rfft(P,2*X)
    G = np.fft.irfft(Phat*Phat)[N]
    total = np.zeros(len(N))
    positive = np.zeros(len(N))
    check = 0.
    first = 1
    while first < X//2:
        pp = primes[(primes>first)&(primes<=2*first)&(primes<X//2)]
        first *= 2
        if not pp.size:
            continue
        w = np.zeros(X+1)
        for p in pp:
            ell = P[p]
            w[2*p::p] += ell
            power = int(p)**2
            while power <= X:
                w[power::power] += ell
                power *= int(p)
        fac = w*f
        expected = coprime_prefix(fac,mu,X)
        h = np.fft.rfft(w,2*X)
        h *= Phat
        actual = np.fft.irfft(h)[N]
        del h
        for j in (0,len(N)//2,len(N)-1):
            n = N[j]
            a = np.dot(P[n-1:0:-1],w[1:n])
            ix = np.arange(1,n,2)
            b = fac[ix[np.gcd(ix,n)==1]].sum()
            check = max(check,abs(a-actual[j])/n,abs(b-expected[j])/n)
        score = (actual/S-expected)/N
        total += score
        positive += np.maximum(0.,score)
    assert check<1.e-9
    assert np.all(positive+1e-10>=total)
    err = G/(S*N)+total-1
    peak = np.argmax(positive)
    print(f"{X} {np.sum(positive**2):.9g} {np.sum(positive**4):.9g} "
          f"{np.sum(positive**6):.9g} {positive[peak]:.9g} {N[peak]} "
          f"{np.max(total):.9g} {np.min(err):.9g} {np.max(err):.9g} {check:.2g}",flush=True)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--powers",type=int,nargs="+",default=[10,12,14,16,18])
    args=p.parse_args()
    print("X sum_Z2 sum_Z4 sum_Z6 peak peak_N max_signed error_min error_max check")
    for i in args.powers:
        run(1<<i)
