"""OMQ2 finite checks. Run with D:/anaconda/python.exe -B check_omq2.py."""
import os
for key in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[key] = "1"
import csv
import math
import numpy as np
from numpy.polynomial import polynomial as poly

cases = [1718, 30030, 510510, 1000000, 1048576, 2000000]
limit = max(cases)
prime = np.ones(limit + 1, dtype=bool)
prime[:2] = False
for p in range(2, math.isqrt(limit) + 1):
    if prime[p]:
        prime[p*p::p] = False
primes = np.flatnonzero(prime)
omega = np.zeros(limit + 1, np.int16)
mu = np.ones(limit + 1, np.int8)
least = np.zeros(limit + 1, np.int32)
for p in reversed(primes.tolist()):
    least[p::p] = p
    mu[p::p] *= -1
    if p*p <= limit:
        mu[p*p::p*p] = 0
    d = p
    while d <= limit:
        omega[d::d] += 1
        d *= p


def shift(f, a, b):
    """Return coefficients of f(a+b*u)."""
    out = np.zeros(len(f))
    for t in f[::-1]:
        out[1:] = a*out[1:] + b*out[:-1]
        out[0] = a*out[0] + t
    return out


def check(n):
    L = math.log(n)
    T = math.exp(math.sqrt(L))
    J = math.ceil(math.log(35000*(1+L)**6) / math.log(4/3))
    m = np.arange(2, n//2)
    m = m[np.gcd(m, n) == 1]
    r = n-m
    x, y = omega[m]-1, omega[r]-1
    k = x+y
    size = len(k)

    def hist(exponent, weights=None):
        return np.bincount(exponent, weights=weights) / size

    A = poly.polyadd(hist(x), hist(y)) / 2
    rho = A[0]
    K = np.array([1.])
    for p in primes[(primes >= 3) & (primes <= 97) & (n % primes != 0)]:
        K = poly.polymul(K, poly.polysub([1.], np.array([1., -2., 1.])/(p-1)**2))
    base = poly.polymul(poly.polymul(A, A), K)
    expo = np.zeros(J+1)
    expo[0] = 1/rho
    for j in range(1, J+1):
        expo[j] = expo[j-1]*math.log(rho)/j
    worst = []

    def scores(Z):
        d = np.convolve(shift(poly.polysub(Z, base), .5, .5), expo)[:J+1]
        d[::2] = 0
        H = 2*d/K[0]
        h = shift(H, -.75, .25)
        err = abs(poly.polyval(-1., h) - (Z[0]/base[0]-1))
        worst.append(err)
        assert err < 1e-10
        return np.abs(H).sum(), np.abs(h).sum()

    def row(g):
        return poly.polyadd(hist(k, g), hist(k+1, 1.-g))

    def both(g, h):
        return poly.polyadd(poly.polyadd(hist(k, g*h), hist(k+1, g+h-2*g*h)),
                            hist(k+2, (1.-g)*(1.-h)))

    Z = hist(k)
    half, eighth = scores(Z)
    V = np.prod(1.-1./primes[primes <= T])
    B = (least[m] > T).astype(float)
    diff = B*mu[r]*(least[r] > T)
    Va = B+diff
    assert np.all(Va[y == 0] == 0)
    delta = poly.polysub(row(Va), row(B))
    z = np.exp(1j*np.pi/3)/8
    test = -(1-z)*np.mean(B*(least[r] > T)*(mu[r]**2)*z**x*(-z)**y)
    assert abs(poly.polyval(z, delta)-test) < 1e-11
    rng = np.random.default_rng(n)
    coin = np.ones(n+1)
    ps = primes[primes <= n]
    coin[ps] = 2.*rng.integers(2, size=len(ps))
    g, h = coin[m], coin[r]
    independent = scores(both(g, h))[1]
    g[k == 0], h[k == 0] = 2., 0.
    U = scores(both(g, h))[1]
    sel = scores(both(1.+(-1.)**(x+1), 1.+(-1.)**(y+1)))[1]
    ref = 1.-(-1.)**k
    reflection = scores(both(ref, ref))[1]
    keep = (k != 0).astype(float)
    erased = scores(both(keep, keep))[1]
    literal, scaled = scores(row(Va/V))[1], scores(row(Va))[1]
    assert min(literal, scaled, U, sel, reflection, erased) > .999
    mask = (B > 0) & (least[r] > T) & (x > 0) & (y > 0)
    q = 1/16
    v = q*q/(2/8) + 1j*math.sqrt(q*q-(q*q/(2/8))**2)
    phase = rho**(2*(v.real-1))*np.sum(v**k[mask])/size
    pos = rho**(2*(v.real-1))*np.sum(q**k[mask])/size
    return dict(N=n, J=J, M=2*size, pairs=2*int(np.sum(k == 0)), Xhalf=half, X8=eighth,
                X_bV=scores(row(B))[1], X_aV=scaled, X_raw_a=literal,
                X_perturb=scores(row(1+diff))[1], X_U=U, X_sel=sel, X_ref=reflection,
                X_erase=erased, X_independent=independent,
                abs_delta_star=abs(test)*rho**(2*(z.real-1)),
                rough_CC=2*int(mask.sum()), envelope_CC=pos, signed_CC=abs(phase),
                data_max_endpoint_err=max(worst))


if __name__ == "__main__":
    rows = [check(n) for n in cases]
    with open("checks.csv", "w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=rows[0].keys())
        writer.writeheader()
        writer.writerows(rows)
    print("Completed", len(rows), "cases.")
