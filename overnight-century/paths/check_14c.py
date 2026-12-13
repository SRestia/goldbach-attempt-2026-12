"""Integer checks of (U17), (U19), (U20), (U22) and the CRT bound."""
from math import gcd, lcm
from itertools import permutations


def check_parameters():
    # Units of .001, taking tau=.001 and keeping a fixed margin.
    cases = [0, 0]
    for alpha in range(350, 551):
        for eta in range(1, 301):
            lam = 2*alpha + eta - 1000
            if lam < 0:
                continue
            if alpha < 500:
                if 3*(alpha+eta) > 1998 or 2*alpha+5*eta > 1998:
                    continue
                omega, chi = eta, min(lam, eta-lam-1)
            else:
                if eta <= 2*alpha-1000 or 6*alpha+3*eta > 3498:
                    continue
                omega, chi = 1000+eta-2*alpha-1, 0
            assert 0 <= omega <= eta and 0 <= 2*chi <= eta
            assert chi <= lam+eta-omega
            assert lam+omega+chi < 2*eta
            assert 4*alpha+8*eta-2*omega-chi < 3000
            assert 8*alpha+8*eta-2*omega-chi < 5000
            assert 3*alpha+2*eta < 2000
            cases[alpha >= 500] += 1
    return cases


def check_pair_counts():
    count = shared = 0
    for y in (12, 23, 44, 87):
        labels = range(y+(y % 2 == 0), 2*y, 2)
        for T in [1, 2, 4, 8]:
            by_pair = [(a, b) for a, b in permutations(labels, 2)
                       if (a-b) % T == 0]
            for d in range(1, 2*y, 2):
                for e in range(1, 2*y, 2):
                    n = sum(a % d == 0 and b % e == 0 for a, b in by_pair)
                    assert n*d*e*T <= 2*(y*y+y*T*min(d, e))
                    count += 1
        for b, B in permutations(labels, 2):
            for w in range(1, 1+gcd(b, B)):
                if b % w or B % w:
                    continue
                for tv in range(1, 1+gcd(b, B)):
                    if b % tv or B % tv:
                        continue
                    assert lcm(b // tv, B // tv)*tv*w <= b*B
                    assert gcd(b // tv, B // tv) % (w // gcd(w, tv)) == 0
                    shared += 1
    return count, shared


if __name__ == '__main__':
    print("U19,U20 admissible index pairs:", check_parameters())
    print("CRT and shared divisors:", check_pair_counts())
