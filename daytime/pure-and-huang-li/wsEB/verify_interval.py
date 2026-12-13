"""Pure Python, exact integer checks. Run in wsEB with python -I -B.

  verify_interval.py make                 generate the list of offsets
  verify_interval.py test                 independent small checks
  verify_interval.py check                check the full interval
  verify_interval.py check START STOP     check indices START <= i < STOP

Index i represents N=B+2+2*i. The file of offsets is untrusted input:
every large prime is certified afresh using only gcd and modular powers.
"""
from math import gcd, isqrt
from pathlib import Path
import sys
import time

B = 4 * 10**18
COUNT = 5_000_000_000
BLOCK = 1 << 22
LIST = Path("offsets.txt")


def require(condition, reason):
    if not condition:
        raise ValueError(reason)


def prime_table(top):
    table = bytearray([1]) * (top + 1)
    table[:2] = bytes(2)
    for p in range(2, isqrt(top) + 1):
        if table[p]:
            table[p*p::p] = bytes((top - p*p)//p + 1)
    return [p for p in range(2, top + 1) if table[p]]


def certifies(q, primes):
    # If d is a prime dividing q, the tested orders force F to divide d-1.
    if q < 3 or not q % 2 or pow(2, q-1, q) != 1:
        return False
    remainder = q-1
    divisors = []
    for p in primes:
        if remainder % p == 0:
            divisors.append(p)
            while remainder % p == 0:
                remainder //= p
            if ((q-1)//remainder)**2 > q:
                break
    if ((q-1)//remainder)**2 <= q:
        return False
    for p in divisors:
        for a in range(2, 65):
            if gcd(pow(a, (q-1)//p, q)-1, q) == 1 and pow(a, q-1, q) == 1:
                break
        else:
            return False
    return True


def offsets(make=False):
    primes = prime_table(40000)
    if make:
        ds = []
        for d in range(1, 2_000_000, 2):
            if certifies(B-d, primes):
                ds.append(d)
            if len(ds) == 640:
                break
        require(len(ds) == 640, "insufficient anchors")
        LIST.write_text("".join(str(d)+"\n" for d in ds), encoding="ascii")
    ds = [int(v) for v in LIST.read_text(encoding="ascii").split()]
    require(ds == sorted(set(ds)) and len(ds) == 640, "bad list")
    for d in ds:
        require(0 < d < 2_000_000 and d % 2 and certifies(B-d, primes),
                ("uncertified offset", d))
    print(f"certified={len(ds)} smallest_offset={ds[0]} largest_offset={ds[-1]}", flush=True)
    return ds


def odd_sieve(lo, size, primes):
    # Entry j corresponds to lo+2*j. lo is odd and >=3.
    require(lo >= 3 and lo % 2 == 1 and size > 0, "invalid sieve window")
    data = bytearray([1])*size
    high = lo + 2*(size-1)
    for p in primes:
        if p == 2:
            continue
        if p*p > high:
            break
        first = (p*p-lo)//2
        if first < 0:
            first %= p
        if first < size:
            data[first::p] = bytes(1+(size-1-first)//p)
    return data


def packed(data):
    # A set bit j means data[j] == 1.
    return sum(int.from_bytes(data[k::8], "little") << k for k in range(8))


def uncovered(start, size, ds, primes):
    # For offset d the complement is 2+2*(start+i)+d.
    lo = 2*start + 2 + ds[0]
    data = odd_sieve(lo, size+(ds[-1]-ds[0])//2, primes)
    bits = packed(data)
    target = (1 << size)-1
    hit = 0
    for k, d in enumerate(ds, 1):
        hit |= bits >> ((d-ds[0])//2)
        if k % 16 == 0 and hit & target == target:
            return 0, k
    return target & ~hit, len(ds)


def trial(n):
    return n >= 2 and all(n % a for a in range(2, isqrt(n)+1))


def test():
    small = prime_table(10000)
    require(small == [i for i in range(10001) if trial(i)], "prime table")
    for q in range(3, 10000, 2):
        require(certifies(q, small) == trial(q), ("certificate", q))
    for q in (341, 561, 1105, 1729, 3215031751, 341550071728321):
        require(not certifies(q, small), ("pseudoprime", q))
    for start in [0, 1, 11, 288, 98765, 456789]:
        for length in (1, 2, 7, 8, 9, 63, 128, 253, 2049):
            for ds in ([1], [3, 9, 29], list(range(5, 51, 2))):
                expected = sum((1 << j) for j in range(length)
                               if not any(trial(2*(start+j+1)+d) for d in ds))
                require(uncovered(start, length, ds, small)[0] == expected,
                        ("bit order or sieve", start, length, ds))
    ds = offsets()
    base = prime_table(isqrt(2*COUNT + ds[-1]))
    for start in (0, BLOCK-13, BLOCK, COUNT-37):
        window = odd_sieve(2*start+2+ds[0], 37, base)
        require(list(window) == [trial(2*(start+j+1)+ds[0]) for j in range(37)],
                ("boundary", start))
    for n in (B+2, B+2*COUNT):
        d = next(d for d in ds if trial(n-B+d))
        print(f"{n} = {B-d} + {n-B+d}")
    print("all tests passed")


def check(start=0, stop=COUNT):
    require(0 <= start < stop <= COUNT, "index range")
    ds = offsets()
    primes = prime_table(isqrt(2*stop + ds[-1]))
    t = time.perf_counter()
    used = blocks = checked = 0
    for pos in range(start, stop, BLOCK):
        size = min(BLOCK, stop-pos)
        left, k = uncovered(pos, size, ds, primes)
        if left:
            first = pos + (left & -left).bit_length()-1
            raise ValueError(("uncovered N in this list", B+2+2*first))
        used = max(used, k)
        checked += size
        blocks += 1
        if blocks % 100 == 0 or pos+size == stop:
            print(f"blocks={blocks} checked={checked} end={B+2*(pos+size)} "
                  f"max_prefix={used} elapsed_s={time.perf_counter()-t:.2f}", flush=True)
    require(checked == stop-start, "missing block")
    print(f"PASS first={B+2*start+2} last={B+2*stop} even_count={checked} uncovered=0")


if __name__ == "__main__":
    args = sys.argv[1:]
    if args == ["make"]:
        offsets(True)
    elif args == ["test"]:
        test()
    elif args == ["check"]:
        check()
    elif len(args) == 3 and args[0] == "check":
        check(int(args[1]), int(args[2]))
    else:
        raise SystemExit(__doc__)
