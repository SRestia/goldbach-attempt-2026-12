"""Tests for r2_twelve.md. Integer counts at X=32, FFT diagnostics elsewhere.
No file output. Run with D:/anaconda/python.exe -B -I r2_mobius_check.py
"""
from math import factorial, log, isqrt
import numpy as np


def make_mu(n):
    mu = np.ones(n+1, dtype=np.int32)
    mu[0] = 0
    lam = np.zeros(n+1)
    prime = np.ones(n+1, dtype=bool)
    for p in range(2,n+1):
        if not prime[p]:
            continue
        prime[2*p::p] = False
        mu[p::p] *= -1
        mu[p*p::p*p] = 0
        y = p
        while y <= n:
            lam[y] = log(p)
            y *= p
    return mu,lam


def exact_small(X,D,mu):
    # Six unordered off-diagonal pairs, each used at most once.
    # Track u and v with a bit mask; exclude square products at the end.
    positive = negative = squares = 0
    valid = [[d for d in range(D+1,n) if n%d == 0 and mu[d]]
             for n in range(2*X+1)]
    for h in range(1,4*X+1):
        state = {0: 1}
        for n in range(max(1,h-2*X),(h+1)//2):
            old = list(state.items())
            for u in valid[n]:
                for v in valid[h-n]:
                    if u == v:
                        continue
                    pair = (1<<u)|(1<<v)
                    for mask,count in old:
                        if not mask & pair and mask.bit_count() < 12:
                            key = mask | pair
                            state[key] = state.get(key,0)+count
        for mask,count in state.items():
            if mask.bit_count()!=12:
                continue
            sign = product = 1
            for d in range(D+1,X+1):
                if (mask>>d)&1:
                    product *= d
                    sign *= int(mu[d])
            if isqrt(product)**2 == product:
                squares += count
            elif sign>0:
                positive += count
            else:
                negative += count
    value = (positive-negative)*64*factorial(6)
    print(f"exact X={X} positive={positive} negative={negative} "
          f"square={squares} G(0,0)={value}")
    assert (positive,negative,squares,value)==(3574,3543,0,1428480)


def calc(X):
    D = round(X**.4)
    while D**5 > X*X:
        D -= 1
    while (D+1)**5 <= X*X:
        D += 1
    mu, lam = make_mu(2*X)
    if X==32:
        exact_small(X,D,mu)
    # Row a-2 contains exactly the terms with multiplier >= a.
    A = (2*X)//(D+1)
    width = 4*X  # index 4X can wrap to the unused slot 0
    f = np.zeros((A-1,2*X+1))
    for a in range(2,A+1):
        f[a-2,(D+1)*a::a] = mu[D+1:2*X//a+1]
    f = np.cumsum(f[::-1], axis=0)[::-1]
    weights = np.log(np.arange(2,A+1)/np.arange(1,A))/log(X)
    tail = log(X)*(weights@f)
    assert max(abs(tail[(lam!=0)&(np.abs(lam-np.log(np.maximum(1,np.arange(len(lam)))))<1e-10)]))<1e-7
    z = np.dot(tail[1:X],tail[X-1:0:-1])
    short = np.zeros(2*X+1)
    for d in range(1,D+1):
        short[d::d] += mu[d]*np.log(np.arange(1,2*X//d+1))
    assert np.max(np.abs(short+tail-lam))<1e-9
    hats = np.fft.rfft(f,width)
    E = 0.
    atzero = 0
    for i, hi in enumerate(hats):
        conv = np.fft.irfft(hats[:i+1]*hi,width)
        ints = np.rint(conv)
        assert np.max(np.abs(ints-conv)) < 1e-6
        if i == 0:
            atzero = sum(int(v)**6 for v in ints[0])
        vals = (ints**6).sum(axis=1)
        E += weights[i]*(2*np.dot(weights[:i],vals[:i])+weights[i]*vals[i])
    assert abs(z)**6 <= E*log(X)**12+1e-3
    print(f"X={X:4} D={D:2} exact_rounded_sum={atzero} Z_X={z:.7g} "
          f"E={E:.8g} E*log^12(X)/X^6={E*log(X)**12/X**6:.8g}")


if __name__ == "__main__":
    for j in range(4,11):
        calc(2**j)
