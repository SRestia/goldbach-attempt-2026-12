"""Finite diagnostic of a single rough Mobius block. Run with Python and NumPy."""
import math
import numpy as np


def rough_mu(n):
    z = math.exp(0.35 * math.log(n)**0.8)
    prime = np.ones(n + 1, dtype=bool)
    prime[:2] = False
    for p in range(2, math.isqrt(n) + 1):
        if prime[p]:
            prime[p*p::p] = False
    a = np.ones(n + 1, dtype=np.int8)
    a[:n//2 + 1] = 0
    a[n] = 0
    # A factor above sqrt(n) can occur only once. Process it by its cofactor.
    root = math.isqrt(n)
    for p in np.flatnonzero(prime[:root+1]):
        if p <= z:
            a[::p] = 0
        else:
            a[::p] *= -1
            a[::p**2] = 0
    small = small_primes(z)
    for j in range(1, n//(root+1) + 1):
        ix = j * (root + 1)
        # Only z-rough cofactors can survive.
        if j > 1 and any(j % p == 0 for p in small):
            continue
        view = a[ix::j]
        view[prime[root+1:n//j+1]] *= -1
    return z, a


def small_primes(z):
    return [p for p in range(2, int(z)+1)
            if all(p % j for j in range(2, math.isqrt(p)+1))]


def test(n):
    z, a = rough_mu(n)
    rng = np.random.default_rng(3702 + n)
    random_a = abs(a) * (2*rng.integers(0, 2, n+1, dtype=np.int8)-1)
    character = np.full(17, -1, np.int8)
    character[0] = 0
    character[(np.arange(1, 17)**2) % 17] = 1
    shadow = abs(a)
    for j in range(17):
        shadow[j::17] *= character[(n-j) % 17]
    models = (a, random_a, shadow)
    stats = np.zeros((3, 4), np.int64)
    for k in range(2, 17, 2):
        for v in range(math.isqrt(n-1)//4+1, math.isqrt(n-1)//2+1):
            if v % 2 == 0:
                continue
            u = np.arange(1, (n//2-1)//(v+k)+1, 2, dtype=np.int64)
            u = u[a[n-u*v] != 0]
            r, s = n-u*v, n-u*(v+k)
            if not u.size:
                continue
            ts = s[:, None] - 2*k*np.arange(1, 18)
            for i, f in enumerate(models):
                raw = f[r]*f[s]
                c = raw.sum()
                b = f[r] @ f[ts].sum(axis=1)
                stats[i] += (abs(raw).sum(), abs(c), abs(b), abs(17*c-b))
    print(f"N={n} z={z:.4f} nonzero={np.count_nonzero(a)}")
    for name, (mass, c, b, diff) in zip(("mu", "iid", "chi17"), stats):
        print(f"{name:6} pairs={mass} raw={c/mass:.6f} "
              f"mean={b/(17*mass):.6f} defect={diff/(17*mass):.6f}")


if __name__ == "__main__":
    for number in (1200000, 4800000, 19200000):
        test(number)
