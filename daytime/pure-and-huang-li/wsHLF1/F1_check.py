"""Finite identities for F1_proof.md. No asymptotic estimate is tested here."""
from math import exp, fsum, isclose, log

LIMIT = 400
divs = [[] for _ in range(LIMIT + 1)]
for d in range(1, LIMIT + 1):
    for k in range(d, LIMIT + 1, d):
        divs[k].append(d)
primes = [p for p in range(2, LIMIT + 1) if len(divs[p]) == 2]
mu = [0] * (LIMIT + 1)
mu[1] = 1
for n in range(2, LIMIT + 1):
    mu[n] = -sum(mu[d] for d in divs[n][:-1])
mangoldt = [0.0] * (LIMIT + 1)
for p in primes:
    k = p
    while k <= LIMIT:
        mangoldt[k] = log(p)
        k *= p

def cutoff(x):
    if x <= 1:
        return 0.0
    if x >= 2:
        return 1.0
    a, b = exp(-1.0 / (x - 1)), exp(-1.0 / (2 - x))
    return a / (a + b)

checks = 0
worst = 0.0
def check(x, y):
    global checks, worst
    if not isclose(x, y, abs_tol=2e-10, rel_tol=1e-12):
        raise ArithmeticError((x, y))
    checks += 1
    worst = max(worst, abs(x - y))

for m in range(1, LIMIT + 1):
    for q in divs[m]:
        assert mu[m] ** 2 * mu[m // q] == mu[m] * mu[q]
        k = m // q
        smooth = [c for c in divs[k] if all(q % p == 0 for p in primes if c % p == 0)]
        assert mu[m] == mu[q] * sum(mu[k // c] for c in smooth)
    if not mu[m]:
        continue
    for p in (p for p in primes if m % p == 0):
        for Q in {p, (m + p) // 2, max(m - 1, p), m, m + 1}:
            small = -mu[m] * sum(mu[k] for k in divs[m // p] if p * k <= Q)
            other = int(m == p) - sum(mu[d] for d in divs[m // p] if d * Q < m)
            assert small == other

for N in range(4, LIMIT + 1, 2):
    L = log(N)
    T = [0.0] * N
    for m in range(1, N):
        for q in divs[m]:
            T[q] += mangoldt[N-m] * mu[m]
    R = fsum(mangoldt[N-m] * mu[m] ** 2 * mangoldt[m] for m in range(1, N))
    for Q in {1, int(N ** 0.51), int(N ** 0.75), N // 2, N - 1}:
        raw = fsum(mu[q] * log(q) * T[q] for q in range(1, Q+1))
        ordinary = fsum(mangoldt[N-m] * mu[m] ** 2 * mu[d] * log(m/d)
                        for m in range(1, N) for d in divs[m] if m > d * Q)
        check(R, raw + ordinary)
    for fraction in (0.01, 0.075, 0.15):
        W = L * fraction
        def central(x):
            return x * (1 - cutoff(x/W) - cutoff(-x/W))
        ordinary, mid = [], []
        for m in range(1, N):
            if not mu[m]:
                continue
            J = fsum(mu[q] * central(log(q) - L/2) for q in divs[m])
            if m > 1:
                p = max(t for t in divs[m] if t in primes)
                by_factor = fsum(mu[d] * (central(log(d) - L/2) +
                                         mu[m] * central(log(m/d) - L/2))
                                 for d in divs[m // p])
                check(J, by_factor)
            mid.append(mangoldt[N-m] * mu[m] * J)
            for d in divs[m]:
                x = log(m/d) - L/2
                ordinary.append(mangoldt[N-m] * mu[d] * x * cutoff(x/W))
        weighted = fsum(mu[q] * (L/2-log(q)) * cutoff((L/2-log(q))/W) * T[q]
                        for q in range(1, N))
        check(R - L/2 * mangoldt[N-1], fsum(ordinary) - weighted + fsum(mid))

N, alpha = 10, 2
missing = fsum(mu[k] * mangoldt[n] * mu[N-n] * log(k/(N-n))
               for k in range(1, N) if alpha * k < N-1
               for n in range(1, N) if (N-n) % k == 0 and n >= N-alpha*k)
check(missing, 2 * log(2)**2)
print("Even N from 4 through", LIMIT)
print("Exact integer divisor checks passed.")
print("Floating-point checks:", checks, "maximum absolute error:", worst)
print("N=10, alpha=2, omitted contribution / log(2)^2:", missing/log(2)**2)

# Extra checks for F1_TypeII.md and F1_dispersion.md.
from math import gcd
total_identity = 0
for n in range(1, LIMIT + 1):
    for U, V in ((1, 1), (7, 3), (4, 16), (30, 12)):
        first = mangoldt[n] if n <= V else 0
        second = fsum(mu[d]*log(n/d) for d in divs[n] if d <= U)
        third = fsum(mu[d]*mangoldt[ell] for d in divs[n] if d <= U
                     for ell in divs[n//d] if ell <= V)
        fourth = fsum(mu[d]*mangoldt[ell] for d in divs[n] if d > U
                      for ell in divs[n//d] if ell > V)
        check(first + second - third + fourth, mangoldt[n])
    if mu[n] != 0:
        for r in divs[n]:
            for Q in {r, (n+r)//2, max(r, n-1), n, n+1}:
                lhs = mu[n]*sum(mu[k] for k in divs[n//r] if k*r <= Q)
                rhs = mu[r]*(int(n == r)-sum(mu[d] for d in divs[n//r] if d*Q < n))
                assert lhs == rhs
                total_identity += 1

# Check CRT bijection and phases in units, including repeated factors.
cases, phases = 0, 0
for uh in (1, 2, 6, 9, 12):
    for a, b, aa, bb in ((2,3,2,3), (4,3,2,9), (3,5,9,2), (1,1,1,1), (1,3,4,3)):
        assert gcd(a*aa, b*bb) == 1
        p1, p2, mod = uh*a*aa, uh*b*bb, uh*a*aa*b*bb
        residues = {(x % p1, x % p2) for x in range(mod) if gcd(x, mod) == 1}
        assert residues == {(x,y) for x in range(p1) if gcd(x,p1)==1
                            for y in range(p2) if gcd(y,p2)==1 and (x-y)%uh == 0}
        cases += 1
        for x in range(mod):
            if gcd(x, mod) != 1:
                continue
            for f, ff, l, ll in ((2,-1,3,1),(-4,5,-2,3),(0,0,1,1)):
                z1 = 17*pow(x,-1,uh*a*b) % (uh*a*b)
                z2 = 17*pow(x,-1,uh*aa*bb) % (uh*aa*bb)
                lhs = l*z1*aa*bb - ll*z2*a*b + f*(x%p1)*b*bb + ff*(x%p2)*a*aa
                rhs = 17*(l*aa*bb-ll*a*b)*pow(x,-1,mod) + (f*b*bb+ff*a*aa)*x
                assert (lhs-rhs)%mod == 0
                phases += 1
print("Vaughan checks:", LIMIT*4, "general complementary identities:", total_identity)
print("CRT cases:", cases, "exact phase checks:", phases)
print("Overall maximum floating-point error:", worst)

