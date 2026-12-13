"""K17. Full signed shift Gram on all sums, with reproducible controls."""
import os
for var in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ[var] = "1"
import math
import numpy as np
from scipy.fft import rfft, irfft, next_fast_len


def data(X, Q):
    prime = np.ones(X + 1, bool)
    prime[:2] = False
    for p in range(2, math.isqrt(X) + 1):
        if prime[p]:
            prime[p*p::p] = False
    w = np.zeros(X + 1)
    w[prime] = np.log(np.flatnonzero(prime))
    mu, phi = np.ones(Q+1, int), np.arange(Q+1)
    for p in np.flatnonzero(prime[:Q+1]):
        mu[p::p] *= -1
        mu[p*p::p*p] = 0
        phi[p::p] -= phi[p::p] // p
    g = np.zeros_like(w)
    for d in range(1, Q+1):
        c = d * np.sum(mu[d::d] * mu[1:Q//d+1] / phi[d::d])
        g[d::d] += c
    return w, g


def measure(a, r):
    X = len(a) - 1
    length = next_fast_len(2 * (X // r + 1), real=True)
    spec = [rfft(a[c::r], length) for c in range(r)]
    mat = np.empty((r, 2*X+1))
    for c in range(r):
        for d in range(c, r):
            conv = irfft(spec[c]*spec[d], length)
            j = (c+d) % r
            col = mat[c, j::r]
            start = (c+d)//r
            col[:start] = 0
            col[start:] = conv[:len(col)-start]
            if d != c:
                mat[d, j::r] = col
    del spec
    # G_i(n) = sum_c mat[c,n] mat[c+i,n]. Test against direct convolution.
    for n in [X//2, X, 2*X-1]:
        lo, hi = max(0, n-X), min(n, X)
        z = a[lo:hi+1] * a[n-hi:n-lo+1][::-1]
        direct = np.bincount(np.arange(lo, hi+1) % r, weights=z, minlength=r)
        assert np.allclose(mat[:, n], direct, rtol=1e-9, atol=1e-6)
    gram = np.zeros((r-1, r-1))
    for start in range(0, 2*X+1, 32768):
        u = mat[:, start:start+32768]
        v = irfft(abs(rfft(u, axis=0))**2, r, axis=0)[1:] / (float(X)**2)
        gram += v @ v.T
        if start <= X < start + u.shape[1]:
            target = v[:, X-start].copy()
    other = gram - np.outer(target, target)
    # Split the gap between the first and third entries as well.
    c, d = np.triu_indices(r, 1)
    M = np.zeros((len(c), len(c)))
    for start in range(0, 2*X+1, 16384):
        u = mat[:, start:start+16384]
        prods = u[c] * u[d] / float(X)**2
        M += prods @ prods.T
    pc = mat[c, X]*mat[d, X] / float(X)**2
    lookup = np.zeros((r, r), dtype=int)
    lookup[c, d] = lookup[d, c] = np.arange(len(c))
    def split(m):
        T = np.zeros((r-1, r-1, r))
        i, j, t = np.ogrid[1:r, 1:r, :r]
        for b in range(r):
            T += m[lookup[b, (b+i)%r], lookup[(b+t)%r, (b+t+j)%r]]
        return T
    T = split(M)
    assert np.allclose(T.sum(axis=-1), gram, atol=1e-10)
    return [mat[:, X].sum()/X, target.sum(), np.abs(gram).sum(),
            np.abs(other).sum(), np.trace(gram), gram.sum(),
            np.abs(T).sum(), np.abs(split(M-np.outer(pc,pc))).sum()]


def run(k, power=0.4):
    X = 2**k
    Q = math.floor(X**power+1e-9)
    r = math.ceil(X**(1/6)-1e-9)
    r += 1 - r%2
    w, g = data(X, Q)
    rng = np.random.default_rng(17000+k)
    thin = 2*w*rng.integers(2, size=X+1)
    shadow = thin.copy()
    pairs = np.flatnonzero((w[:X//2] > 0) & (w[:X//2:-1] > 0))
    shadow[X-pairs] = 2*w[X-pairs]*(shadow[pairs] == 0)
    shadow[X//2] = 0
    assert not np.any((shadow > 0) & (shadow[::-1] > 0))
    for label, weights in [('prime', w), ('coin', thin), ('shadow', shadow)]:
        out = measure(weights-g, r)
        print(k, Q, r, label, *(f'{s:.8g}' for s in out), flush=True)


if __name__ == '__main__':
    import sys
    print('k Q r model B(X)/X off(X)/X^2 Gram Gram_without_X trace signed split split_without_X')
    for exponent in (16, 18, 20, 22):
        run(exponent, 1/3 if '--third' in sys.argv else 0.4)
