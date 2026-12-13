"""Exact finite checks for VS1. Run with -I -B -S, no third-party modules."""
from math import gcd, comb, prod
from random import Random


def check(N, primes_to_z):
    # The supplied short prime lists are checked separately below.
    mu, tau, phi = [1]*(N+1), [0]*(N+1), list(range(N+1))
    factors = [[] for _ in range(N+1)]
    primes = []
    for p in range(2, N+1):
        if factors[p]:
            continue
        primes.append(p)
        for n in range(p, N+1, p):
            factors[n].append(p)
            phi[n] -= phi[n]//p
            mu[n] = -mu[n] if n % (p*p) else 0
    for d in range(1, N+1):
        for n in range(d, N+1, d):
            tau[n] += 1
    from decimal import Decimal, localcontext
    with localcontext() as ctx:
        ctx.prec = 50
        z = (Decimal('0.35')*Decimal(N).ln()**Decimal('0.8')).exp()
        assert [p for p in primes if p <= z] == primes_to_z
        assert min(abs(z-p) for p in primes) > Decimal('0.001')
    H = 0
    while (H+1)**100 <= N**49:
        H += 1
    sieve = prod(primes_to_z)
    es = [e for e in range(1, min(N, sieve)+1) if sieve % e == 0]
    div = [[] for _ in range(N+1)]
    for d in range(1, N+1):
        if mu[d]:
            for n in range(d, N+1, d):
                if mu[n]:
                    div[n].append(d)

    rng, chi = Random(101+N), [0]*(N+1)
    for p in primes:
        if p == N//2:
            chi[p] = -1
        elif p > N//2 and chi[N-p]:
            chi[p] = -chi[N-p]
        else:
            chi[p] = 2*rng.getrandbits(1)-1
    assert all(chi[p] != 1 or chi[N-p] != 1 for p in primes)
    half = [2*rng.getrandbits(1) for _ in range(N+1)]

    direct = lifted = killed = shared = qdiv = bound = actual = 0
    scores = [0]*4
    for q in range(1, H+1):
        g = gcd(N, q)
        Q = q//g
        assert gcd(N//g, Q) == 1
        expect = {}
        cur, lo, hi = [0]*4, [0]*4, [0]*4
        for m in range(q, N//2, q):
            r = N-m
            if not mu[r]:
                continue
            assert mu[g]
            s = sum(r % p == 0 for p in primes_to_z)
            rough = int(s == 0)
            assert rough == sum(mu[e] for e in es if r % e == 0)
            err = abs(rough-(1-s))
            assert err <= comb(s, 2)
            actual += tau[q]*tau[r]*err
            bound += tau[q]*tau[r]*comb(s, 2)
            sign = prod(chi[p] for p in factors[r])
            for i, w in enumerate((mu[r], 1, 1-(1+sign)*(1-mu[r]), half[r]*mu[r])):
                cur[i] += rough*w
                lo[i] = min(lo[i], cur[i])
                hi[i] = max(hi[i], cur[i])
            for e in es:
                if r % e:
                    continue
                for d in div[r]:
                    expect[(r, e, d)] = mu[r]*mu[d]*mu[e]
        for i in range(4):
            scores[i] += tau[q]*(hi[i]-lo[i])
        direct += len(expect)
        if mu[g]:
            for e in es:
                ell = g*e//gcd(g, e)
                if gcd(ell//g, Q) != 1:
                    killed += 1
                    continue
                for d0 in div[ell]:
                    t0 = ell//d0
                    for u in range(1, (N-1)//ell+1):
                        if not mu[u] or gcd(u, ell*Q) > 1:
                            continue
                        for v in range(N//(2*ell*u)+1, (N-1)//(ell*u)+1):
                            if not mu[v] or gcd(v, ell*Q*u) > 1:
                                continue
                            n = (ell//g)*u*v
                            # Integer sum of all nonprincipal characters by orthogonality.
                            nonprincipal = phi[Q]*int(n % Q == (N//g) % Q)-1
                            if not (1+nonprincipal):
                                continue
                            r, d = ell*u*v, d0*u
                            coeff = mu[e]*mu[t0]*mu[v]
                            assert (1+nonprincipal)*coeff == phi[Q]*expect.pop((r, e, d))
                            lifted += 1
                            shared += gcd(g, Q) > 1
                            qdiv += (q > 1 and Q == 1 and gcd(r, sieve) == 1)
        assert not expect
    assert direct == lifted
    print(N, format(z, '.4f'), H, direct, shared, qdiv, killed, actual, bound, *scores)


if __name__ == '__main__':
    print('N z H coeff shared qdiv killed tail2 bound2 mu mu2 U independent')
    for n in (16384, 21758, 30030):
        check(n, [2, 3, 5, 7])
