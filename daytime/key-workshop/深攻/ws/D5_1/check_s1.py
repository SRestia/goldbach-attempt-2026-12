"""Finite signed S1 checks. Run with D:/anaconda/python.exe -B check_s1.py."""
import os
for key in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[key] = "1"

from math import isqrt, log, exp, prod
import numpy as np


def check(n):
    h = 1 / 16
    L = log(n)
    z, y = exp(.35 * L**.8), exp(L**.5)
    cutoff = n**(h/4)
    assert 1 < cutoff < 2
    end = n//2-1
    prime = np.ones(n+1, dtype=bool)
    prime[:2] = False
    sq = isqrt(n)
    for p in range(2, sq+1):
        if prime[p]:
            prime[p*p::p] = False
    ps = np.flatnonzero(prime)
    k = ps.searchsorted(sq+1)
    # mu, Liouville, and two completely multiplicative colourings
    data = np.ones((4, n+1), dtype=np.int8)
    data[:, 0] = 0
    rng = np.random.default_rng(51000+n)
    signs = np.full((4, len(ps)), -1, dtype=np.int8)
    signs[2:] = 2*rng.integers(0, 2, (2, len(ps)), dtype=np.int8)-1
    left = np.flatnonzero((ps < n//2) & prime[n-ps])
    signs[2, ps.searchsorted(n-ps[left])] = -signs[2, left]
    signs[2, ps == n//2] = -1
    for i in range(k):
        p = int(ps[i])
        data[0, p::p] *= -1
        data[0, p*p::p*p] = 0
        power = p
        while power <= n:
            data[1:, power::power] *= signs[1:, i, None]
            power *= p
    for a in range(1, sq+1):
        j = ps.searchsorted(n//a+1)
        data[:, a*ps[k:j]] *= signs[:, k:j]
    mu, lam, U, iid = data
    assert np.array_equal(data[:, ps], signs)
    assert np.all((mu == 0) | (mu == lam))
    assert np.array_equal(mu[1:13], [1, -1, -1, 0, -1, 1, -1, 0, 0, 1, -1, 0])
    assert np.count_nonzero(mu) == sum(int(mu[d])*(n//(d*d)) for d in range(1, sq+1))
    # Compute the actual II coefficient from proper prime power divisors.
    # Since 1 < U=V < 2, c_U(a)=-1 for every a>1.
    ii = np.zeros(end+1)
    mangoldt = np.zeros(end+1)
    small = isqrt(end)
    for p in ps[ps <= small]:
        power = int(p)
        while power <= end:
            mangoldt[power] = log(p)
            ii[2*power::power] -= log(p)
            power *= int(p)
    large = ps[(ps > small) & (ps <= end)]
    mangoldt[large] = np.log(large)
    for a in range(2, small+1):
        b = large[:large.searchsorted(end//a+1)]
        ii[a*b] -= np.log(b)
    rough = np.ones(end+1, dtype=bool)
    rough[0] = False
    for p in ps[ps <= z]:
        rough[n % p::p] = False
    m = np.flatnonzero(rough)
    r = n-m
    assert np.max(abs(mangoldt[m]-ii[m]-np.log(m))) < 1e-11
    H = np.full(len(m), .5)
    G = np.zeros(len(m))
    lr = np.log(r)
    pos = np.full(end+1, -1, dtype=np.int32)
    pos[m] = np.arange(len(m), dtype=np.int32)
    for d in range(2, sq+1):
        if not mu[d]:
            continue
        i = pos[n % d::d]
        i = i[i >= 0]
        t = .5-log(d)/lr[i]
        s = t/h-1
        f = np.where(s >= 1, t, 0.)
        mid = (s > 0) & (s < 1)
        v = s[mid]
        f[mid] = t[mid]/(1+np.exp(np.clip(1/v-1/(1-v), -700, 700)))
        H[i] += mu[d]*f
        G[i] += (mu[d]-mu[r[i]//d])*np.maximum(t-f, 0)
    u = mu[r]
    sf = u*u
    assert np.max(abs(prime[r].astype(float)-sf*((1-u)*H+G))) < 1.e-10
    if n == 1_000_000:
        # Independently factor all rough arguments to check the sieve and H.
        from itertools import combinations
        trial_primes = ps[:k].tolist()
        for ix, x in enumerate(r):
            rem = int(x)
            factors = []
            squarefree = True
            for q in trial_primes:
                if q*q > rem:
                    break
                if rem % q == 0:
                    factors.append(q)
                    rem //= q
                    while rem % q == 0:
                        squarefree = False
                        rem //= q
            if rem > 1:
                factors.append(rem)
            assert factors[0] > z and u[ix] == squarefree*(-1)**len(factors)
            total = 0.
            for j in range(len(factors)+1):
                for terms in combinations(factors, j):
                    t = .5-log(prod(terms))/log(x)
                    if t <= h:
                        continue
                    s = t/h-1
                    total += (-1)**j*t/(1 if s >= 1 else 1+exp(min(700, 1/s-1/(1-s))))
            assert abs(total-H[ix]) < 1.e-12
    w = prime[m]*np.log(m)
    odd = ps[(ps > 2) & (n % ps == 0)]
    M = .6601618158468696*n/L*prod((p-1)/(p-2) for p in odd)
    ry = np.ones(len(r), dtype=bool)
    my = np.ones(len(m), dtype=bool)
    for p in ps[ps <= y]:
        ry &= r % p != 0
        my &= m % p != 0
    ha = my*(1+u*ry)/prod(1-1/p for p in ps[ps <= y])
    print(f"N={n} h={h} z={z:.6f} y={y:.6f} U=V={cutoff:.6f} M={M:.5f} pairs={len(left)}")
    print("model              B/M        I/M        T/M    (B-I-T)/M  pair/M")
    def row(name, W, nu, c=1):
        F = H*nu
        B = W@F
        I = np.log(m)@F
        T = ii[m]@F
        P = W@(prime[r]*c)
        assert abs((mangoldt[m]@F)-I-T) < 1.e-6
        print(f"{name:14s}"+"".join(f"{v/M:11.6f}" for v in (B, I, T, B-I-T, P)))
        return T, P
    truth, P = row("true", w, u)
    def colour(name, sign):
        c = 1+sign[r]
        W = w*(1+sign[m])
        nu = sf-c*(sf-u)
        assert abs(W@(sf*(H+c*G)-nu*H)-W@(prime[r]*c)) < 1.e-6
        result = row(name, W, nu, c)
        # Separate variant using W(b) instead of Lambda(b).
        column = np.zeros(end+1)
        for p in ps[ps <= small]:
            column[2*p::p] -= (1+int(sign[p]))*log(p)
        selected = large[sign[large] > 0]
        for a in range(2, small+1):
            b = selected[:selected.searchsorted(end//a+1)]
            column[a*b] -= 2*np.log(b)
        print(" " * 14 + f"column variant T_b/M = {column[m]@(H*nu)/M:.6f}")
        return result
    t1, p1 = colour("U", U)
    t2, p2 = colour("U_flip", lam*U)
    assert p1 == p2 == 0 and abs(t1+t2-2*truth) < 1.e-6
    row("1+lambda_R", w, sf, 1+lam[r])
    row("1+lambda_L", (1+lam[m]).astype(float), u)
    row("HA2", ha, u)
    colour("iid", iid)
    ts, p3 = row("shadow", w, (3*u-mu[m])*.5)
    assert p3 == P
    assert abs(ts-1.5*truth+.5*ii[m]@(H*mu[m])) < 1.e-6
    print(f"O_z/M={w@(sf*H)/M:.6f} C_z/M={w@(sf*G)/M:.6f} E_z/M={w@(sf*abs(G))/M:.6f}", flush=True)


if __name__ == "__main__":
    for number in (1_000_000, 10_000_000, 20_000_000):
        check(number)
