"""有理数回归。用整数格上的长度代替对数，质因子只按编号相异。"""
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations, product
from math import comb, factorial, prod
from collections import Counter


@lru_cache(None)
def divisors(v):
    return tuple(tuple(a for a, n in zip(c, e) for _ in range(n))
                 for c in [tuple(Counter(v))]
                 for e in product(*(range(v.count(a)+1) for a in c)))


@lru_cache(None)
def quotient(v, d):
    return tuple(sorted((Counter(v)-Counter(d)).elements()))


@lru_cache(None)
def mobius(v):
    return (-1)**len(v) if len(v) == len(set(v)) else 0


@lru_cache(None)
def rising(z, v):
    return prod(prod(Q(z+i, i+1) for i in range(e))
                for e in Counter(v).values())


def partitions(n, minimum=1):
    if not n:
        yield ()
    for a in range(minimum, n+1):
        for v in partitions(n-a, a):
            yield (a,)+v


def check_constants():
    for a, b in enumerate((834, 764, 683, 611, 551), start=1):
        f = sum(comb(a-1,i-1)*Q(5*i,6*a)**i/factorial(i)
                for i in range(1,a+1))
        assert f < Q(b,1000)
    def u(i):
        return Q(5*i,6)**i/(factorial(i-1)*factorial(i))
    assert sum(map(u,range(1,8)))+Q(16,11)*u(8) < Q(51,10)
    print("M17 (112): rational bounds verified")


def check_identities():
    L = 21
    def t(v):
        return Q(sum(v),L)
    def smooth(v):
        return not v or 2*max(v) < L
    def short(v):
        return 2*sum(v) < L
    @lru_cache(None)
    def a(v):
        return sum(mobius(quotient(v,d))/(1-t(d)) for d in divisors(v))
    @lru_cache(None)
    def stop(v):
        return (1-t(v))*sum(a(d) for d in divisors(v) if short(d))
    @lru_cache(None)
    def cross(v):
        return sum(Q(p,L)*a(quotient(v,(p,)))
                   for p in v if short(quotient(v,(p,))))
    @lru_cache(None)
    def b(z,d):
        return sum(rising(-z,a)*rising(z,quotient(d,a))/(1-t(a))
                   for a in divisors(d))
    @lru_cache(None)
    def kernel(z,v):
        return (1-t(v))*sum(b(z,d)*rising(-z,quotient(v,d))
                            for d in divisors(v)
                            if short(d) and smooth(quotient(v,d)))
    def pp(v):
        return Q(v[0],L) if len(set(v)) == 1 else 0
    total = distinct = 0
    for l in range(L):
        for v in partitions(l):
            total += 1
            for z in (Q(-1), Q(-1,3), Q(0), Q(2,5), Q(1), Q(2), Q(3)):
                phi = sum(kernel(z,d)*rising(z,quotient(v,d))
                          for d in divisors(v))
                expected = int(not v)+z*int(not short(v) and len(v)==1)
                if smooth(v) and not short(v):
                    expected += z*sum(b(z,d)*pp(quotient(v,d))
                                      for d in divisors(v) if short(d))
                assert phi == expected
                if short(v):
                    assert kernel(z,v) == rising(-z,v)
                if not smooth(v):
                    assert kernel(z,v) == 0
                elif mobius(v):
                    assert kernel(z,v) == (-z)**len(v)*stop(v)
            if not mobius(v):
                continue
            distinct += 1
            assert 0 <= stop(v) <= 1
            assert stop(v) == 1-sum(cross(d) for d in divisors(v) if not short(d))
            r = tuple(p for p in v if 2*p<L)
            assert sum(mobius(d)*stop(d) for d in divisors(r)) == (
                int(not r) - int(not short(r))*mobius(r)*cross(r))
            if smooth(v) and not short(v):
                for f in (Q(1,5), Q(1,2), Q(1)):
                    c1 = c2 = 0
                    for d in divisors(v):
                        if short(d):
                            continue
                        h = f*(2*t(d)-1)
                        c1 += f*h**(len(d)-2)*(1-h)**(len(v)-len(d))
                        k = -sum(mobius(e)*(1-2*t(e))**(len(d)-2)
                                 for e in divisors(d) if short(e))
                        assert k >= 0
                        c2 += f**(len(d)-1)*k
                    assert c1 == c2
            for m in range(1,5):
                def one_tag(x):
                    return Q(L,L-x)**m-1
                F = sum(mobius(d)*(1-t(d))**m*(1+sum(map(one_tag,d)))
                        for d in divisors(r))
                # 逐球投放，状态为仍未命中的格子。
                state = {frozenset(r): Q(1)}
                for _ in range(m):
                    next_state = Counter()
                    for missing,prob in state.items():
                        next_state[missing] += prob*(1-Q(sum(missing),L))
                        for x in missing:
                            next_state[missing-{x}] += prob*Q(x,L)
                    state = next_state
                assert F == state[frozenset()] - sum(
                    one_tag(x)*state[frozenset([x])] for x in r)
                assert F == 1 if not r else F <= 0
                if len(r)==1 or len(r)>=m+2:
                    assert F == 0
    print("M19 (125)-(129), M20 (135), M22 (146)-(148):",
          total, "monomials,", distinct, "squarefree")


def check_lattice():
    # M21 的有限格版本。每个正整数 k 的坐标测度为 1/k。
    L = 14
    def subsets(v):
        for size in range(len(v)+1):
            yield from combinations(v,size)
    def g(k):
        return (1-Q(k,L))*(1+Q(k,7)**2)
    def tag(v):
        return prod(Q(x,L) for x in v)*factorial(len(v))*(1+sum(v))
    def measure(v):
        return Q(1,prod(v)*prod(map(factorial,Counter(v).values())))
    @lru_cache(None)
    def tagged(d):
        return (-1)**len(d)*g(sum(d))*sum(map(tag,subsets(d)))
    def f(v):
        small = tuple(x for x in v if 2*x<=L)
        return sum(map(tagged,subsets(small)))
    for sign in (-1,1):
        lhs = sum(sign**len(v)*measure(v)*f(v) for v in partitions(L))
        # H=exp_*(sign e)*(delta+sum (-sign)^h b_h)
        H = [sum(sign**len(v)*(-1)**len(small)*measure(v)*tag(small)
                 for v in partitions(l)
                 for small in [tuple(x for x in v if 2*x<=L)])
             for l in range(L+1)]
        if sign == -1:
            rhs = g(L)*sum(H)-g(L-1)*sum(H[:-1])
        else:
            rhs = g(L)*H[-1]+sum(H[l]*(g(l)-g(l+1)) for l in range(L))
        assert lhs == rhs
    print("M21 (141) lattice counterpart: both signs verified at L =",L)


if __name__ == "__main__":
    check_constants()
    check_identities()
    check_lattice()
