"""Integer checks of the two untwisted identities and the fraction lifting step.

The small inputs exercise the finite algebra only. They do not test the
asymptotic exceptional-set hypothesis F.
"""
import json
from math import gcd, isqrt

from jiu1_r2_check import factor_tables


def algebra(n):
    prime, om = factor_tables(n)
    lam = (1-2*(om % 2)).tolist()
    mu = lam[:]
    rhs = [1]*(n+1)
    for p in range(2, n+1):
        if not prime[p]:
            continue
        for m in range(p*p, n+1, p*p):
            mu[m] = 0
        r = p
        while r <= n:
            rhs[r] = p*lam[r]*(-1)
            r *= p
    num, den = [1]*(n+1), [1]*(n+1)
    ident = [0]*(n+1)
    rec = [0]*(n+1)
    for d in range(1, n+1):
        if mu[d]:
            for m in range(1, n//d+1):
                x = d*m
                ident[x] += lam[m]
                if lam[m] < 0:
                    den[x] *= d
                else:
                    num[x] *= d
    for d in range(1, isqrt(n)+1):
        for m in range(1, n//(d*d)+1):
            rec[d*d*m] += mu[d]*lam[m]
    for x in range(1, n+1):
        assert ident[x] == int(x == 1) and rec[x] == mu[x]
        c = rhs[x]
        assert (num[x] == den[x]*c if c >= 1 else den[x] == -c*num[x])
    return lam


def test(W, A, B, primes, lam):
    assert 4*A*B < W
    seen = set()
    y = kept = excluded = points = rows = nonempty = mass = 0
    biggest = 0
    for a in range(A,2*A):
        for b in range(B,2*B):
            if gcd(a,b) != 1 or gcd(a*b,W) != 1:
                continue
            # Synthetic lower cuts and product cut to exercise interval endpoints.
            ml, nl = W//(10*a), W//(13*b)
            z = W*W//(7*a*b)
            pairs = []
            for m in range(ml+1, (W-1)//a+1):
                n, rem = divmod(W-a*m, b)
                if rem == 0 and n > nl and m*n > z:
                    pairs.append((m,n))
            if not pairs:
                continue
            rows += 1
            lo, hi = pairs[0][0], pairs[-1][0]
            bottom, top = pairs[-1][1], pairs[0][1]
            valid = [(m,n) for m,n in pairs if gcd(a*m,b*n)==1]
            points += len(valid)
            y += abs(sum(lam[m]*lam[n] for m,n in valid))
            for k in primes:
                assert W % k
                viable = [(m,n) for m,n in valid if (a*b*m*n)%k]
                excluded += len(valid)-len(viable)
                kept += len(viable)
                if a*b%k==0:
                    continue
                q = k*W
                found = []
                for t in range(1,k):
                    alpha = ((t*W-a)*pow(b,-1,q)) % q
                    if gcd(alpha,q)>1:
                        continue
                    assert (q,alpha) not in seen
                    seen.add((q,alpha))
                    direct = []
                    for m in range(lo, hi+1):
                        n = alpha*m % q
                        if bottom <= n <= top and gcd(m,n)==gcd(m*n,q)==1:
                            direct.append((m,n))
                    assert direct == [(m,n) for m,n in viable if t*m%k==1]
                    assert len(direct)*q <= q+2*hi*top
                    found.extend(direct)
                    nonempty += int(bool(direct))
                    s = abs(sum(lam[m]*lam[n] for m,n in direct))
                    biggest = max(biggest, s)
                    mass += s
                assert sorted(found) == viable
    assert points*len(primes) == kept+excluded
    assert y*len(primes) <= mass+excluded
    return dict(W=W,A=A,B=B,k=primes,rows=rows,points=points,
                classes=len(seen),nonempty=nonempty,kept=kept,excluded=excluded,
                original_abs_sum=y,lifted_abs_sum=mass,largest_abs_sum=biggest)


if __name__ == '__main__':
    n = 65536
    lam = algebra(n)
    windows = [(1001,4,7,[5,17,19]), (2048,7,11,[5,7,11]),
               (3003,11,13,[5,17,19]), (10007,16,19,[13,17,19]),
               (30030,16,33,[17,19,23]), (65521,12,19,[7,11,13])]
    trials = [test(*args,lam) for args in windows]
    print(json.dumps(dict(identity_limit=n,tests=trials,
                     totals={key:sum(r[key] for r in trials) for key in
                     ['classes','nonempty','kept','excluded','rows','points']}),
                     indent=2))
