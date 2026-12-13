"""Numerical checks for r2_sieve.md. No file output.
Run D:/anaconda/python.exe -B -I r2_sieve_check.py.
Integer proper-divisor sums, floating point diagnostic ratios.
"""
from math import exp, log, sqrt
import numpy as np


def sieve(n):
    # The least prime factor is used only for the roughness condition.
    # Prime tests below also use a separate sum over all proper divisors.
    spf = np.arange(n + 1, dtype=np.int32)
    for i in range(2, int(sqrt(n)) + 1):
        if spf[i] == i:
            row = spf[i*i::i]
            np.minimum(row, i, out=row)
    primes = np.flatnonzero(spf[2:] == np.arange(2, n + 1)) + 2
    return spf, primes


def sigma_star(n):
    # List divisors in pairs d <= b. Include each divisor exactly once.
    out = np.ones(n+1, dtype=np.int64)
    out[:2] = 0
    for d in range(2, int(sqrt(n)) + 1):
        out[d*d] += d
        out[d*d+d::d] += d + np.arange(d+1, n//d+1)
    return out


def effective(w):
    if w.size == 0:
        return 0.
    return np.sum(w)**2 / np.sum(w*w)


def paired_example(spf, primes, c2):
    # Two disjoint families, exactly the same h on every test.
    # Keep both targets multiples of 4 to exclude a fixed point.
    N = 1048576
    limit = N+4096
    pr = primes[(primes>2) & (primes<limit)]
    isp = np.zeros(limit+1,dtype=bool)
    isp[pr] = True
    def pairs(n):
        a = pr[pr <= n//2]
        return a[isp[n-a]]
    occupied = np.zeros(limit+1,dtype=bool)
    main = pairs(N)
    occupied[main] = True
    occupied[N-main] = True
    small = next(k for k in range(512,7,-4)
                 if not np.any(occupied[pairs(k)] | occupied[k-pairs(k)]))
    rng = np.random.default_rng(14072)
    ps = np.minimum(.5,2/np.sqrt(np.log(pr)))
    h = np.ones(limit+1)
    h[pr] = (rng.random(len(pr))>=ps)/(1-ps)
    for n in (small,N):
        p = pairs(n)
        h[p] = 2*rng.integers(0,2,len(p))
        h[n-p] = 2-h[p]
        assert np.all(h[p]*h[n-p] == 0)
    print(f"weighted targets {small} and {N}  true unordered counts {len(pairs(small))} and {len(main)}")
    q = pr[pr<=N//2]
    q = q[spf[N-q]>=exp(sqrt(log(N)))]
    m = N-q
    a = np.ones(len(m))
    b = m.copy()
    while (b>1).any():
        d = spf[b]
        a *= h[d]
        b //= d
    v = h[q]*(1+np.sqrt(m)*a/sigma_star(N)[m])
    B = N*c2/(log(N)**2)
    print("weighted S, sum_h, support, K/B, limit",len(q),h[q].sum(),
          np.count_nonzero(h[q]),effective(v)/B,exp(-np.euler_gamma)*sqrt(log(N))-.5)
    deltas = []
    for n in range(N+2,limit+1,2):
        p = pairs(n)
        order = 2-(p==n-p).astype(np.int32)
        deltas.append(np.sum(order*(h[p]*h[n-p]-1)))
    print("neighbor count, max |weighted-true|, RMS",len(deltas),np.max(np.abs(deltas)),
          sqrt(np.mean(np.square(deltas))))


def test(n, spf, primes, c2, thin):
    L = log(n)
    b = n*c2/(L*L)
    u = n
    while u > 1:
        d = int(spf[u])
        if d > 2:
            b *= (d-1)/(d-2)
        while u % d == 0:
            u //= d
    k = np.searchsorted(primes, n//2, side="right")
    ps = primes[1:k]
    m = n-ps
    s = sigma_star(n)[m]
    assert np.array_equal(spf[m] == m, s == 1)
    w = 1 + np.sqrt(m)/s
    assert np.max(w[s>1]) <= 2.000000001
    r = np.sum(s == 1)
    for tag in ("10","var"):
        if tag == "10":
            rough = np.array([int(i)**10 >= n for i in spf[m]])
            mask = np.isin(ps % 7, (1,2,3,4))
            threshold = 5.
        else:
            t = exp(sqrt(L))
            assert abs(t - round(t)) > 1e-10
            rough = spf[m] >= t
            mask = thin[1:k]
            threshold = exp(-np.euler_gamma)*sqrt(L)-.5
        assert rough[s == 1].all()
        comp = rough & (s > 1)
        shadow = comp & mask
        S = int(np.sum(rough))
        K = effective(w[rough])
        K0 = effective(w[comp])
        Ka = effective(w[shadow])
        assert K <= S + 1e-7
        assert K0 <= S-r + 1e-7
        # After deleting the small ends, the surviving positions
        # are precisely the rough composites in that row.
        print(f"{n:8d} {tag:>3} {b:10.3f} {S:7d} {r:6d} "
              f"{S/b:8.5f} {r/b:8.5f} {(S-r)/b:8.5f} "
              f"{K/b:8.5f} {K0/b:8.5f} {Ka/b:8.5f} {threshold:8.5f}")


if __name__ == "__main__":
    c = exp(-np.euler_gamma)
    f2 = c*(3 - 2*log(2))
    tail = (c*(13/4 - 2*log(2))-1)/f2
    print("c, F2, tail, S_lower, S_upper, K_lower")
    print(c, f2, tail, c*(10-4*tail), 10*c/f2, .96*c*(10-4*tail))
    centers = [10000, 100000, 200000, 1000000, 1000004, 1048576, 2000000, 4000000]
    n = max(centers)
    spf, primes = sieve(n)
    odd = primes[1:]
    c2 = np.prod(1-1.0/(odd-1)**2)
    # Tail of the product bracketed by using every integer above n.
    print("C2 product/truncation endpoints", c2*(n-1)/n, c2)
    rng = np.random.default_rng(20261212)
    thin = rng.random(len(primes)) > 2 / np.sqrt(np.log(primes))
    print("       N tag          B       S      r      S/B      r/B      C/B      K/B     K0/B     KA/B    limit")
    for N in centers:
        test(N, spf, primes, c2, thin)
    paired_example(spf,primes,c2)
