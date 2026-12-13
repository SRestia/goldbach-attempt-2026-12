"""Independent check of T3N2_c. Stdout only, no external data."""
import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
import math
import numpy as np
from decimal import Decimal, getcontext


def sieve(n):
    prime = np.ones(n, dtype=bool)
    prime[:2] = False
    for p in range(2, math.isqrt(n - 1) + 1):
        if prime[p]:
            prime[p*p::p] = False
    primes = np.flatnonzero(prime)
    mu = np.ones(n, dtype=np.int8)
    mu[0] = 0
    for p in primes[primes <= (n-1)//2]:
        mu[p::p] *= -1
    mu[primes[primes > (n-1)//2]] = -1
    lam = mu.copy()
    for p in primes[primes*primes < n]:
        mu[p*p::p*p] = 0
        d = int(p)**2
        while d < n:
            lam[d::d] *= -1
            d *= int(p)
    return prime, primes, mu, lam


def rough(n, primes, z):
    out = np.ones(n, dtype=bool)
    out[0] = False
    for p in primes[primes <= z]:
        out[p::p] = False
    return out


def jacobi():
    n, z, q = 400, 13, 11
    flags, ps, mu, _ = sieve(n)
    ps = ps[ps < n//2]
    u = mu * rough(n, np.flatnonzero(flags), z)
    u[:n//2+1] = 0
    x = np.zeros(n//2)
    x[ps] = np.log(ps)
    c = np.convolve(x, u)
    ix = np.arange(len(c))
    sel = ix % q == n % q
    lhs = c[sel] @ c[sel] / 4
    chars = np.zeros((q-1, q), complex)
    for k in range(q-1):
        chars[:, pow(2, k, q)] = np.exp(2j*np.pi*np.arange(q-1)*k/(q-1))
    tau = chars @ np.exp(2j*np.pi*np.arange(q)/q)
    rhs = complex(c @ c / (4*q))
    for j, a in enumerate(chars):
        for k, b in enumerate(chars):
            coeff = tau[j]*tau[k]*tau[(-j-k) % (q-1)]*a[-n % q]*b[-n % q]
            i = c @ np.convolve(x*a[np.arange(len(x)) % q].conj(),
                                u*b[np.arange(n) % q].conj())
            rhs += coeff*i/(4*q*(q-1)**2)
    getcontext().prec = 50
    # Integer certificate. lhs - rhs = log(q)/(4q) * sum A_p log(p).
    A = {}
    for p in ps:
        a = sum((q*int((q+r-n) % q == 0)-1)*int(u[r])*int(u[q+r-p])
                for r in np.flatnonzero(u) if 0 <= q+r-p < n)
        if a:
            A[int(p)] = a
    gap = Decimal(q).ln() * sum(a*Decimal(p).ln() for p, a in A.items())/(4*q)
    assert abs(lhs-rhs-float(gap)) < 1e-9
    print("Jacobi lhs, rhs, difference, integer coefficients", lhs, rhs, gap, A)


def test(n):
    prime, ps, mu, lam = sieve(n)
    h = n//2
    p = ps[ps < h]
    L = np.log(n)
    z = np.exp(.35*L**.8)
    R = rough(n, ps, z)
    rz = mu*R
    rz[:h+1] = 0
    w = np.zeros(h)
    w[p] = np.log(p)
    M = .6601618158468696*n/L*math.prod((int(t)-1)/(int(t)-2)
                                     for t in ps if t > 2 and n % t == 0)
    qs = ps[(ps >= 613) & (ps <= 661) & (n % ps != 0)]
    small = ps[(ps >= 3) & (ps <= z) & (n % ps != 0)]
    size = 1 << (n+h-1).bit_length()
    fft = np.fft.rfft(rz, size)
    print("N,z,M,sum(mu_z),q-small,q-large", n,z,M,rz.sum(),small,qs)
    print("model     B(N)/M  small   large   fourth   RMS  meanBound  qBound")

    def measure(name, src, y=rz):
        src = np.asarray(src, dtype=np.float64)
        prod = fft if y is rz else np.fft.rfft(y, size)
        b = np.fft.irfft(np.fft.rfft(src, size)*prod, size)[:n+h]/(2*M)
        assert abs(b[n] - src[1:]@y[:h:-1]/(2*M)) < 1e-10
        assert abs(b.sum()-src.sum()*y.sum()/(2*M)) < 1e-7
        def energy(mods):
            return np.sqrt(np.mean([np.sum(b[n % q::q]**2) for q in mods]))
        # Use 2N as an upper bound on support length in the two lower bounds.
        vals = (b[n], energy(small), energy(qs), np.sum(b**4)**.25,
                np.sqrt(b@b/n), abs(b.sum())/(2*n)**.75,
                np.sqrt(np.mean([b[n % q::q].sum()**2/(2*n/q+1) for q in small])))
        print(f"{name:9s}", " ".join(f"{v:.6f}" for v in vals))
    measure("true", w)
    rng = np.random.default_rng(20261212+n)
    # Lower-half choices coincide with independent sampling. Orient prime pairs
    # oppositely on the upper half so U+U omits n.
    U = np.zeros(n, bool)
    U[ps] = rng.integers(2, size=len(ps))
    U[h] = False
    pair = p[prime[n-p]]
    U[n-pair] = ~U[pair]
    assert not np.any(U[1:] & U[:0:-1])
    measure("U", 2*w*U[:h])
    measure("random", 2*w*rng.integers(2, size=h))
    measure("V", w*(~prime[(-np.arange(h)) % n]))
    measure("lambdaL", (1+lam[:h])*(np.arange(h)>0))
    measure("lambdaR", w, rz*(1+lam))
    for name, t in (("HA2z",z), ("HA2y",np.exp(np.sqrt(L)))):
        mask = rough(n, ps, t)
        v = np.prod(1.-1./ps[ps<=t])
        measure(name, mask[:h]/v*(1+(mu*mask)[(-np.arange(h))%n]))


if __name__ == "__main__":
    jacobi()
    for N in (100000, 150000, 1000000):
        test(N)
