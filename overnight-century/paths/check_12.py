"""Small checks for 12A and 12B. No numerical estimate enters their proofs."""
from functools import lru_cache
from itertools import product
from math import gcd, pi, exp, ceil
from cmath import exp as cexp


def e(x):
    return cexp(2j*pi*x)


def inv(a, q):
    return pow(a, -1, q)


def divisors(a):
    return [x for x in range(1, a+1) if a % x == 0]


def mu(a):
    for d in range(2, a+1):
        if a % d == 0:
            return 0 if a % (d*d) == 0 else -mu(a//d)
    return 1


@lru_cache(None)
def units(q):
    return tuple((x, inv(x, q)) for x in range(q) if gcd(x, q) == 1)


@lru_cache(None)
def ks(a, b, q):
    return sum(e(((a*y+b*x) % q) / q) for x, y in units(q))


def check_p5():
    cases = ties = nontrivial = phases = 0
    for t1, t2 in [(2, 3), (3, 2), (6, 10), (6, 15), (3, 3), (5, 6)]:
        g = gcd(t1, t2)
        u, v = t1//g, t2//g
        Q = t1*v
        for b, l, cp, sp, h in product(range(-v, v+1), range(1, 5),
                                     range(1, 10), range(1, 7), range(-7, 8)):
            w = gcd(b, v)
            r, p, b0 = v//w, t1*w, b//w
            if gcd(cp*l, Q) > 1 or gcd(h, p) > 1:
                continue
            a = (-b0*inv(u, r)) % r
            H = abs(h)*r
            C = sp*Q
            left = [x for x in range(C) if ((h-sp*p*l*a)*x-cp) % C == 0]
            right = [m for m in range(H) if (m*(sp*p-h*inv(l*a, r))+cp) % H == 0]
            assert sorted(((h*x-cp)//(sp*p)) % H for x in left) == right
            cases += 1
            for m in right:
                x = (cp + m*sp*p)//h
                assert x % C in left
                assert r*h*x == cp*r+C*m
                d = gcd(m, H)
                assert cp % d == h % d == 0 and gcd(d, Q) == 1
                z, k, c0, D = m//d, h//d, cp//d, H//d
                assert gcd(z, D) == 1
                assert (sp - inv(p, D)*(d*k*inv(l*a,r)-c0*inv(z,D))) % D == 0
                sig = 1 if h > 0 else -1
                for n, j in [(-2, 3), (0, -4), (5, 1)]:
                    lhs = n*sp + sig*j*z
                    rhs = (-sig*n*d*inv(l*g*w*b0, r)*abs(k)
                           - c0*n*inv(p, D)*inv(z, D)+sig*j*z)
                    assert (lhs-rhs) % D == 0
                    phases += 1
                ties += gcd(h, r) > 1
                nontrivial += d > 1
    print(f"P4 through P7: {cases} classes, {phases} unit phases, "
          f"{ties} gcd(h,r)>1, {nontrivial} d>1")


def check_p11():
    cases = 0
    worst = 0.
    for p, C, m, n, j in product(range(1, 7), range(1, 19), range(1, 10),
                                 range(1, 9), [1, -2, 4, -6, 8]):
        if gcd(p, C*m) > 1:
            continue
        ip = inv(p, C)
        left = ks(m*n*ip, j, C)
        right = sum(mu(a)*a*v*ks(m//a*ip, n*j//(a*v*v), C//(a*v))
                    for a in divisors(gcd(m, n, C))
                    for v in divisors(gcd(n//a, abs(j), C//a)))
        worst = max(worst, abs(left-right))
        cases += 1
    assert worst < 1e-10
    print(f"P11: {cases} Selberg identities, max error {worst:.2e}")


def compare_p1_p7(t1, t2, c, H, A, s):
    """Gaussian W. Use finite Fourier inversion in s' instead of continuous
    Poisson, for a single s. Compare all signs, zeros and real normalizations.
    Truncation five Gaussian widths gives a very small numerical tail.
    """
    g = gcd(t1, t2)
    u, v = t1//g, t2//g
    Q, M = t1*v, H*v
    assert gcd(c, Q) == 1
    C = s*Q
    left = 0j
    right = 0j
    jmax = ceil(5*C/A)
    js = [j for j in range(-jmax, jmax+1) if j]
    def f(j):
        return exp(-pi*(j*A/C)**2)*e(-j*A/C)
    hmax = ceil(5*H)
    for x, y in units(C):
        hu = sum(exp(-pi*(h/H)**2)*e((c*h*v*y % C)/C)
                 for h in range(-hmax, hmax+1))
        hv = sum(exp(-pi*(h/H)**2)*e((-c*h*u*y % C)/C)
                 for h in range(-hmax, hmax+1))
        left += hu*hv*sum(f(j)*e((j*x % C)/C) for j in js)/C
    for l in divisors(gcd(c, s)):
        sp, cp = s//l, c//l
        for d in divisors(cp):
            c0 = cp//d
            kmax = ceil(5*C/(d*M))
            for k in range(-kmax, kmax+1):
                if k == 0:
                    continue
                sig = 1 if k > 0 else -1
                v1 = M*d*k/C
                # G(v1,y) = exp(-pi*(v1^2+(y+(u/v)*v1)^2)).
                bmax = ceil((5+abs((u/v)*v1))*v/H)
                for b in range(-bmax, bmax+1):
                    w = gcd(b, v)
                    b0, r, p = b//w, v//w, t1*w
                    if gcd(p, k) > 1:
                        continue
                    G = exp(-pi*(v1*v1+(b0*H/r+(u/v)*v1)**2))
                    if G < 1e-21:
                        continue
                    D = abs(k)*r
                    acc = 0j
                    for n in range(D):
                        twist = e(-sig*n*d*inv(l*g*w*b0,r)/r-n*sp/D)
                        acc += twist*sum(
                            f(j)*e(c*j/(d*k*C))*ks(-c0*n*inv(p, D), sig*j, D)
                            for j in js)
                    right += mu(l)*H*H*G*acc/(C*D)
    return abs(left-right)


if __name__ == "__main__":
    check_p5()
    check_p11()
    tests = [(2, 3, 5, 1.45, 11.3, 2), (3, 2, 25, 1.8, 19., 5),
             (2, 2, 9, 2.7, 8., 6), (6, 10, 7, 3.3, 50., 1)]
    errors = [compare_p1_p7(*params) for params in tests]
    print(f"P1 vs finite P7: {len(errors)} Gaussian tests, max error {max(errors):.2e}")
    assert max(errors) < 1e-10
