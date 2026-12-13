"""Finite rescaled-arc diagnostic. No snapshot code is imported."""
import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
import math
import numpy as np
from scipy.signal import fftconvolve


def primes_mu(n):
    mu = np.ones(n + 1, np.int8)
    mu[0] = 0
    flags = np.ones(n + 1, bool)
    flags[:2] = False
    for p in range(2, math.isqrt(n) + 1):
        if flags[p]:
            flags[p*p::p] = False
    primes = np.flatnonzero(flags)
    for p in primes:
        mu[p::p] *= -1
        if p*p <= n:
            mu[p*p::p*p] = 0
    return primes, mu


def kernel(n, q0, height, M, mu):
    # Coefficients of 1_D from reduced centers, with 0 and 1 joined.
    assert 2 * height * q0 < n
    end = n + 2*M
    t = np.arange(end + 1, dtype=float)
    mask = np.zeros(end + 1)
    mask[0] = 1.
    for q in range(1, q0+1):
        c = np.zeros(end + 1)
        for d in range(1, q+1):
            if q % d == 0 and mu[q//d]:
                c[::d] += d * int(mu[q//d])
        width = 2 * height / (q*n)
        mask -= width * c * np.sinc(width*t)
    assert abs(mask[0] - 1 + sum(2*height/(q*n)*sum(math.gcd(a,q)==1
        for a in range(q)) for q in range(1,q0+1))) < 1e-10
    mask = np.r_[mask[:0:-1], mask]
    h = np.arange(-2*M,2*M+1)
    packet = np.where(h%2 == 0, (M-abs(h)//2)/float(M*M), 0.)
    assert abs(packet.sum()-1) < 1e-12
    return mask[2*M:-2*M], fftconvolve(mask, packet, mode="valid")


def evaluate(n, v, primes, mu, R, masks, genuine):
    g = v.copy()
    for p in primes:
        g[::p] -= g[:n//p+1].copy()
    if genuine:
        assert np.max(np.abs(g[1:] + mu[1:]*np.log(np.arange(1,n+1)))) < 1e-10
    deep, broad = masks
    def filtered(a):
        return fftconvolve(v,a,mode="valid")[::-1]
    c = filtered(deep-broad)
    mass = v @ c / n
    packet = v @ filtered(broad) / n
    pieces = []
    z = np.zeros(n+1)
    for k in range(1,n//(R+1)+1):
        z[R+1:n//k+1] += c[k*(R+1)::k]
    for d in range(1,R+1):
        z[d] = c[d::d].sum()
    z *= g/n
    low = z[:R+1].sum()
    while R < n:
        pieces.append(z[R+1:2*R+1].sum())
        R *= 2
    err = abs(mass-low-sum(pieces))
    assert err < 2e-9
    score = math.sqrt(len(pieces))*np.linalg.norm(pieces)
    contrast = math.sqrt(len(pieces))*np.linalg.norm(pieces-np.mean(pieces))
    return [v@v[::-1]/n, mass+packet, packet, low, sum(pieces), score, contrast, err]


def experiment(n):
    primes, mu = primes_mu(n)
    R = math.isqrt(math.isqrt(n))
    q0 = int(np.cbrt(n))
    while (q0+1)**3 <= n:
        q0 += 1
    M = int(n**0.6)
    while (M+1)**5 <= n**3:
        M += 1
    while M**5 > n**3:
        M -= 1
    masks = kernel(n,q0,q0,M,mu)
    v = np.zeros(n+1)
    v[primes] = np.log(primes)
    for p in primes[primes <= math.isqrt(n)]:
        x = p*p
        while x <= n:
            v[x] = np.log(p)
            x *= p
    rng = np.random.default_rng(14000+n)
    coin = rng.integers(0,2,n//2+1)
    orbit = np.minimum(primes,n-primes)
    keep = (coin[orbit] == (2*primes < n)) & (2*primes != n)
    u = v.copy()
    u[primes] *= 2*keep
    assert not np.any(np.isin(n-primes[keep],primes[keep]))
    control = v.copy()
    control[primes] *= 2*rng.integers(0,2,len(primes))
    for label, weight in [('Lambda',v),('orbit',u),('iid',control)]:
        row = evaluate(n,weight,primes,mu,R,masks,label=='Lambda')
        print(n,q0,R,M,label,*(f'{x:.6g}' for x in row),flush=True)


if __name__ == '__main__':
    print('n q0 R M weight rep deep packet low sumHigh score contrast error')
    for e in (16,18,20):
        for offset in (0,2,14):
            experiment(2**e+offset)
