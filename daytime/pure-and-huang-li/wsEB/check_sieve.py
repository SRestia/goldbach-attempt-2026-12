"""Integer-only verification of the two prime-sum upper bounds up to 10^6.
Run from wsEB: D:/anaconda/python.exe -I -B check_sieve.py
"""
from math import isqrt

SCALE = 10**18
TERMS = 20
TOP = 10**6


def reduced_log_floor(a, b):
    # 0 <= a/b <= 1/3; return a lower approximation to
    # SCALE * log((b+a)/(b-a)). The missing tail is less than one unit.
    num = 2*SCALE*a
    den = b
    value = 0
    for j in range(TERMS):
        value += num // ((2*j+1)*den)
        num *= a*a
        den *= b*b
    return value


def check():
    if 2*SCALE*9 >= 8*(2*TERMS+1)*3**(2*TERMS+1):
        raise ValueError("log tail")
    log2 = reduced_log_floor(1, 3)
    table = bytearray([1])*(TOP+1)
    for p in range(2, isqrt(TOP)+1):
        if table[p]:
            table[p*p::p] = bytes((TOP-p*p)//p+1)
    totals = [0, 0]
    gaps = [(100*SCALE, 0), (100*SCALE, 0)]
    checked = 0
    for p in range(7, TOP+1):
        if not table[p]:
            continue
        m = p.bit_length()-1
        d = 1 << m
        lo = m*log2 + reduced_log_floor(p-d, p+d)
        hi = lo + (m+1)*(TERMS+1)
        for j, c in enumerate((158, 150)):
            den = p-j-1
            totals[j] += (hi+den-1)//den
            if lo-totals[j] < c*(SCALE//100):
                raise ValueError(("prime sum", p, j))
            gaps[j] = min(gaps[j], (lo-totals[j], p))
        checked += 1
    print(f"PASS tested_primes={checked} range=[7,{TOP}] scale={SCALE}")
    for j, (bound, prime) in enumerate(gaps):
        print(f"denominator=p-{j+1} min_lower_bound={bound}/{SCALE} at_p={prime}")


if __name__ == "__main__":
    check()
