"""Integer checks for the simultaneous short-difference and divisibility lemma."""

from fractions import Fraction as F
from math import gcd, lcm
from random import Random


def check_congruence():
    rng = Random(1505226)
    counts = [0, 0, 0, 0]
    for _ in range(52000):
        s, sp = [rng.randint(1, 60) for _ in range(2)]
        B = lcm(s, sp)
        allowed = [i for i in range(1, 61) if gcd(i, B) == 1]
        v, vp = rng.choices(allowed, k=2)
        A = lcm(v, vp)
        h, hp = [rng.choice((-1, 1)) * rng.randint(1, 80)
                 for _ in range(2)]
        Q = A * B
        R1, R2 = Q//(v*s), Q//(vp*sp)
        assert gcd(R1, R2) == 1
        R = hp*R2 - h*R1
        if R == 0:
            continue
        Z = 1 << (abs(R).bit_length() - 1)
        for q in (q for q in range(1, B+1) if B % q == 0):
            q1 = gcd(q, B//s)
            q2 = gcd(q, B//sp)
            q3 = q//(q1*q2)
            assert q == q1*q2*q3 and gcd(q1, q2) == 1
            assert gcd(B//s//q1, q3) == gcd(B//sp//q2, q3) == 1
            left = R % q == 0
            right = (hp % q1 == h % q2 == 0
                     and ((h//q2)*(B//s//q1)*vp
                          -(hp//q1)*(B//sp//q2)*v) % q3 == 0)
            assert left == right
            counts[0] += 1
            if left:
                assert q < 2*Z
                counts[1] += 1
                counts[2] += gcd(q1*q2, q3) != 1
                counts[3] += gcd(h//q2, q3) != 1
    print("Congruences, hits, shared factors, nonunit leading term", counts)
    assert min(counts) > 0


def test_parameters(g, d, k, w, n):
    th = F(7, 64)
    v = d+k-g
    lam = 2*d+k-1
    b = 2*v-w
    q = 4*v-w
    assert 0 <= w <= v
    if w >= 1+k-2*g:
        return False
    loss = (lam + th/n + F(n-1, 2*n)*max(q, F(1, 2))
            + max(q, n*(b+k))/(2*n))
    if loss >= g:
        return False
    assert 2*lam < g and lam < b <= q/2
    assert th*lam + (k-v)/2 - v/(2*n) <= 0
    assert q*th < v/2
    return True


def check_grid():
    count = [0, 0, 0]
    for g0 in range(350, 501, 5):
        for d0 in range(500, 615, 5):
            for k0 in range(5, 171, 10):
                g, d, k = [F(x, 1000) for x in (g0, d0, k0)]
                bound = min(d+k-g, 1+k-2*g-F(1, 10000))
                for w in (F(0), bound/2, bound):
                    for n in (2, 3, 4):
                        count[n-2] += test_parameters(g, d, k, w, n)
    print("V20 strict cases for j0 = 2, 3, 4", count)


def check_example():
    g, d, k, w = [F(x, 1000) for x in (480, 578, 30, 69)]
    assert test_parameters(g, d, k, w, 2)
    th = F(7, 64)
    v = d+k-g
    lam = 2*d+k-1
    b = 2*v-w
    q = 4*v-w
    r1 = (lam + th/2 + max(q, F(1, 2))/4 + max(q, 2*(b+k))/4) - g
    r2 = (lam+max(q/2, F(1, 4))+max(0, lam+k-w)/2)-g
    r3 = 4*d+7*k/2-1-3*g+th/2
    assert r1 < 0 < min(r2, r3)
    print("Example exponents for V20, (33.1), (32.1) first", r1, r2, r3)


if __name__ == "__main__":
    check_congruence()
    check_example()
    check_grid()
