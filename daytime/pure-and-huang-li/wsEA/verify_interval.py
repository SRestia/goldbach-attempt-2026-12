"""Deterministic finite Goldbach check above 4*10**18. No external data.

Run with D:/anaconda/python.exe -I -B verify_interval.py
The search for factors and witnesses is separate from certificate verification.
All large prime certificates are generated in memory on each run.
"""

from math import gcd, isqrt, prod
from functools import lru_cache


B = 4 * 10**18
WIDTH = 10**10
BLOCK_WIDTH = 10**8
PRIME_BUDGET = 640


def odd_sieve(limit):
    """ASCII flags at index j for the odd number 2*j+1 <= limit."""
    size = (limit + 1) // 2
    flags = bytearray(b"1") * size
    flags[0] = ord("0")
    for p in range(3, isqrt(limit) + 1, 2):
        if flags[p // 2] == ord("1"):
            start = p * p // 2
            flags[start::p] = b"0" * ((size - 1 - start) // p + 1)
    return flags


TRIAL = [2] + [2 * j + 1 for j, b in enumerate(odd_sieve(1000)) if b == ord("1")]
CERT = {2: (0, ())}


def split(n):
    """Pollard rho, with a bounded search per polynomial and batched gcd."""
    for c in range(1, 101):
        x = y = 2
        for _ in range(2048):
            acc = 1
            for _ in range(64):
                x = (x * x + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                acc = acc * (x - y) % n
            d = gcd(acc, n)
            if d == n:
                break
            if d > 1:
                return d
    raise RuntimeError(f"factor search failed for {n}")


def factor(n):
    factors = []
    for p in TRIAL:
        if p * p > n:
            break
        while n % p == 0:
            factors.append(p)
            n //= p
    if n > 1:
        if make_cert(n):
            factors.append(n)
        else:
            d = split(n)
            factors.extend(factor(d))
            factors.extend(factor(n // d))
    return factors


def make_cert(n):
    if n in CERT:
        return True
    # Only a rejection filter, never a primality certificate.
    if n < 3 or n % 2 == 0 or pow(2, n - 1, n) != 1:
        return False
    factors = tuple(factor(n - 1))
    for r in set(factors):
        if not make_cert(r):
            raise RuntimeError(f"uncertified factor {r}")
    for a in range(2, min(n, 1002)):
        if pow(a, n - 1, n) != 1:
            return False
        if all(gcd(pow(a, (n - 1) // r, n) - 1, n) == 1 for r in set(factors)):
            CERT[n] = (a, factors)
            return True
    raise RuntimeError(f"witness search exhausted for {n}")


@lru_cache(maxsize=None)
def verify_prime(n):
    """Check Lucas certificates from scratch, trusting only the prime 2."""
    if n == 2:
        return True
    if n < 3 or n not in CERT:
        return False
    a, factors = CERT[n]
    if prod(factors) != n - 1 or not 1 < a < n:
        return False
    if pow(a, n - 1, n) != 1:
        return False
    for r in set(factors):
        if not (2 <= r < n and verify_prime(r)):
            return False
        if gcd(pow(a, (n - 1) // r, n) - 1, n) != 1:
            return False
    return True


def block_flags(start, size, small_primes):
    """ASCII flags for start+1, start+3, ..., start+2*size-1 (start even)."""
    flags = bytearray(b"1") * size
    if start == 0:
        flags[0] = ord("0")
    high = start+2*size-1
    for p in small_primes:
        if p*p > high:
            break
        j = (max(p*p, start+1)-start-1)//2
        j += (-(start+1+2*j)*((p+1)//2)) % p
        if j < size:
            flags[j::p] = b"0" * ((size-1-j)//p+1)
    return flags


def main():
    offsets = []
    for d in range(1, 10**6, 2):
        p = B - d
        if all(p % r for r in TRIAL) and make_cert(p):
            if not verify_prime(p):
                raise RuntimeError(f"invalid certificate for {p}")
            offsets.append(d)
            if len(offsets) == PRIME_BUDGET:
                break
    if len(offsets) != PRIME_BUDGET:
        raise RuntimeError("insufficient large primes")
    limit = WIDTH + offsets[-1]
    print(f"certified={len(offsets)} first_d={offsets[0]} last_d={offsets[-1]} "
          f"checked_nodes={verify_prime.cache_info().currsize} sieve_limit={limit}", flush=True)

    small_primes = [2*j+1 for j,b in enumerate(odd_sieve(isqrt(limit))) if b == ord("1")]
    wheel_flags = odd_sieve(464561)
    if len({p % 30030 for p in range(3, 464562, 2)
            if gcd(p, 30030) == 1 and wheel_flags[p//2] == ord("1")}) != 5760:
        raise RuntimeError("missing reduced residue for the model")
    print("All 5760 reduced classes modulo 30030 hit by primes through 464561", flush=True)
    if WIDTH % BLOCK_WIDTH or BLOCK_WIDTH % 2:
        raise ValueError("expected equal even blocks")
    count = BLOCK_WIDTH//2
    mask = (1 << count)-1
    maximum = 0
    for start in range(0, WIDTH, BLOCK_WIDTH):
        flags = block_flags(start, count+(offsets[-1]+1)//2, small_primes)
        flags.reverse()
        bits = int(flags, 2)
        del flags
        covered = 0
        for k, d in enumerate(offsets, 1):
            # N=B+start+2+2*i, p=B-d, q=start+2*(i+(d+1)//2)+1.
            covered |= bits >> ((d + 1) // 2)
            if k % 32 == 0 or k == len(offsets):
                if covered & mask == mask:
                    break
        if covered & mask != mask:
            missing = mask & ~covered
            first_i = (missing & -missing).bit_length() - 1
            raise RuntimeError(f"first uncovered even N={B + start + 2 + 2 * first_i}")
        maximum = max(maximum,k)
        print(f"through={start+BLOCK_WIDTH} used={k} remaining=0", flush=True)
    print(f"PASS {WIDTH//2} even N from {B + 2} to {B + WIDTH} inclusive, max_used={maximum}")


if __name__ == "__main__":
    main()
