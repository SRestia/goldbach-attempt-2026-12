"""Finite certificates for reflected weights. No floating-point decisions or output files."""
import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
from fractions import Fraction as F
from math import gcd, isqrt
import numpy as np

S = 10**40


def factor_tables(n):
    prime = np.ones(n, dtype=bool)
    prime[:2] = False
    usable = prime.copy()  # remove 1 and all p^k with k >= 2, retain primes
    lam = np.ones(n, dtype=np.int8)
    cofactor = np.arange(n, dtype=np.int32)
    for p in range(2, isqrt(n - 1) + 1):
        if not prime[p]:
            continue
        prime[p*p::p] = False
        v = p
        while v < n:
            if v != p:
                usable[v] = False
            lam[v::v] *= -1
            cofactor[v::v] //= p
            v *= p
    lam[cofactor > 1] *= -1
    return prime, usable, lam


def log_step(n):
    # Sum the scaled terms of 2 atanh(1/(2n-1)), rounding each down.
    den = t = 2*n - 1
    square = t*t
    acc = 0
    j = 1
    while (term := (2*S)//(den*j)):
        acc += term
        den *= square
        j += 2
    return acc


def transpose(a):
    return list(map(list, zip(*a)))


def multiply(a, b):
    cols = transpose(b)
    return [[sum(x*y for x, y in zip(row, col)) for col in cols] for row in a]


def inverse(a):
    size = len(a)
    aug = [list(row) + [F(i == k) for k in range(size)] for i, row in enumerate(a)]
    for i in range(size):
        p = next(j for j in range(i, size) if aug[j][i])
        aug[i], aug[p] = aug[p], aug[i]
        aug[i] = [t/aug[i][i] for t in aug[i]]
        for j in range(size):
            if i != j:
                aug[j] = [u-aug[j][i]*v for u, v in zip(aug[j], aug[i])]
    return [row[size:] for row in aug]


def enclose(value):
    a = (value * 10**8).__floor__()
    return f"[{a}/10^8, {a+1}/10^8]"


def certificate(n, modulus, parts, bins):
    assert n <= 12_100_000 and n % 12 == 0
    assert (2*S)//(3**89) == 0
    # Each log step has < 50/S absolute error, each individual log ratio
    # uses <= n consecutive steps. All |log ratios| < 17.
    assert 35 * 50 * n**2 * 10**22 < S
    eps = F(1, 10**22)  # absolute error of any moment sum
    prime, usable, lam = factor_tables(n)
    assert not prime[n//2]
    # Only use m < r and obtain the other order by reflection. Build the
    # same moment arrays for both orders in one pass, with integer entries.
    expected = int(np.count_nonzero(prime[1:] & prime[:0:-1]))
    half = n//2
    left = np.arange(1, half, dtype=np.int32)
    right = n-left
    eligible = (lam[left] == -1) & (lam[right] == -1) & usable[left] & usable[right]
    eligible &= (left % 2 != 0) & (left % 3 != 0)
    del left, right
    cells = {}
    for residue in range(modulus):
        if gcd(residue, modulus) == 1:
            for segment in range(parts):
                cells[residue, segment] = [[[0]*4 for _ in range(bins)] for _ in range(4)]
    # Sum log increments from either end. Each step is evaluated at most twice.
    log_n = sum(log_step(j) for j in range(2, n+1))
    log_m, log_r = -log_n, 0
    for m in range(1, half):
        r = n - m
        if m > 1:
            log_m += log_step(m)
        log_r -= log_step(r+1)
        if not eligible[m-1]:
            continue
        for a, b, x, y in ((m, r, log_m, log_r), (r, m, log_r, log_m)):
            typ = 2*int(prime[a]) + int(prime[b])
            seg, j = divmod((parts*bins*a)//n, bins)
            s = cells[a % modulus, seg][typ][j]
            s[0] += 1
            s[1] += x
            s[2] += y
            s[3] += x*y
    scales = (1, S, S, S*S)
    lo, hi, norm, err = F(1), F(0), F(0), F(0)
    represented = 0
    for cell in cells.values():
        rhs = [[F(sum(row), div)] for row, div in zip(transpose(cell[3]), scales)]
        represented += rhs[0][0]
        for donor in cell[:3]:
            a = [[F(x, div) for x in row] for row, div in zip(transpose(donor), scales)]
            at = transpose(a)
            q = multiply(at, inverse(multiply(a, at)))
            assert multiply(a, q) == [[F(i == j) for i in range(4)] for j in range(4)]
            qnorm = max(sum(map(abs, row)) for row in q)
            x = [row[0] for row in multiply(q, rhs)]
            assert bins*eps*qnorm < 1
            rho = qnorm*eps*(1+bins*max(map(abs, x)))/(1-bins*eps*qnorm)
            lo, hi = min(lo, min(x)-rho), max(hi, max(x)+rho)
            err, norm = max(err, rho), max(norm, qnorm)
    assert represented == expected and 0 < lo <= hi < 1
    print(f"N={n} modulus={modulus} pieces={parts} bins={bins} ordered_PP={expected}")
    print(f"cells={len(cells)} systems={len(cells)*3} min_bound={enclose(lo)} max_bound={enclose(hi)}")
    print(f"max_right_inverse_norm={enclose(norm)} max_error < {int(err*10**24)+1}/10^24", flush=True)


if __name__ == "__main__":
    certificate(3_000_084, 72, 1, 10)
    certificate(12_000_036, 12, 3, 8)
