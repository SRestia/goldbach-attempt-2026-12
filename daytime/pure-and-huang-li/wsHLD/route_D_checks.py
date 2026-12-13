"""路线 D 的小样本恒等式检查。只用标准库，不读写数据文件。

以有理数乘积精确表示线性对数和的指数，避免浮点误差。
有限枚举只能检查符号、互素条件、区间端点，不能证明任何渐近上界。
"""

from collections import Counter
from cmath import exp
from fractions import Fraction
from functools import lru_cache
from itertools import combinations
from math import gcd, log, pi


U, D = 2, 3


@lru_cache(None)
def divisors(n):
    return tuple(d for d in range(1, n + 1) if n % d == 0)


@lru_cache(None)
def factors(n):
    """返回含重数的素因子列。"""
    out = []
    p = 2
    while p * p <= n:
        while n % p == 0:
            out.append(p)
            n //= p
        p += 1
    if n > 1:
        out.append(n)
    return tuple(out)


def mu(n):
    f = factors(n)
    return 0 if len(set(f)) < len(f) else (-1) ** len(f)


def exp_lambda(n):
    """exp(Λ(n))，从素数幂定义直接计算。"""
    f = factors(n)
    return f[0] if len(set(f)) == 1 else 1


def exp_P(n, lower, upper):
    value = Fraction(1)
    for d in divisors(n):
        if lower < d <= upper:
            value *= Fraction(d) ** mu(d)
    return value


@lru_cache(None)
def split_mu(k):
    rho = gamma = 0
    for a in divisors(k):
        for b in divisors(k // a):
            if max(a, b) <= U:
                rho += mu(a) * mu(b)
            if min(a, b) > U:
                gamma += mu(a) * mu(b)
    short = mu(k) if k <= U else 0
    assert mu(k) == 2 * short - rho + gamma
    return short, rho, gamma


def crt_products(N, q, B):
    """独立枚举 ρ 对应的中段。先容斥，再以 CRT 枚举每个 n 的贡献。"""
    terms = [Fraction(1) for _ in range(N)]
    for a in range(1, U + 1):
        for b in range(1, U + 1):
            if gcd(a * b, q * N) != 1:
                continue
            for e in divisors(q * N):
                r = q * a * b * e
                for d in range(D + 1, B + 1):
                    if gcd(d, N * r) != 1:
                        continue
                    power = mu(a) * mu(b) * mu(e) * mu(d)
                    if not power:
                        continue
                    # n ≡ 0 (mod d)，n ≡ N (mod r)。只取 1 ≤ n < N。
                    start = d * ((N * pow(d, -1, r)) % r) or d * r
                    for n in range(start, N, d * r):
                        terms[n] *= Fraction(d) ** power
    return terms


def check_pair(N, q):
    B = max(5, N // (3 * q))
    crt = crt_products(N, q, B)
    direct = expanded = middle = recombined = Fraction(1)
    k_count = 0
    # y = 0 给出空和。以下依次加上 n = y 处的跳跃。
    for n in range(1, N):
        recombined *= crt[n]
        if (N - n) % q == 0:
            k = (N - n) // q
            k_count += 1
            assert mu(q * k) == mu(q) * mu(k) * (gcd(q, k) == 1)
            short, rho, gamma = split_mu(k)
            if gcd(n, N) == 1:
                direct *= Fraction(exp_lambda(n)) ** mu(N - n)
            if gcd(k, q * N) == 1:
                lo = exp_P(n, 0, D)
                mid = exp_P(n, D, B)
                hi = exp_P(n, B, n)
                bracket = (lo ** mu(k) * (mid * hi) ** (2 * short)
                           * mid ** (-rho) * (mid * hi) ** gamma
                           * hi ** (-rho))
                expanded *= bracket ** (-mu(q))
                middle *= mid ** rho
        assert direct == expanded, (N, q, n, "T")
        assert middle == recombined, (N, q, n, "CRT")
    return k_count


def check_cut():
    """N=10，α=2。以 log(p)log(l) 的整数系数比较移动截断及整段。"""
    N, alpha = 10, 2
    original, moving, full = Counter(), Counter(), Counter()
    for n in range(1, N):
        m, p = N - n, exp_lambda(n)
        if p == 1:
            continue
        for d in divisors(m):
            if d > alpha:
                for ell in factors(d):
                    original[p, ell] -= mu(m) ** 2 * mu(d)
        for k in divisors(m):
            if alpha * k >= N:
                continue
            for ell in factors(m // k):
                coefficient = -mu(m) * mu(k)
                full[p, ell] += coefficient
                if n < N - alpha * k:
                    moving[p, ell] += coefficient
    original.subtract(moving)
    full.subtract(moving)
    assert not any(original.values())
    # 两个非零边界项 (n,k,d) = (4,3,2), (8,1,2)。
    assert {key: v for key, v in full.items() if v} == {(2, 2): 2}
    print(f"N=10, alpha=2: full - moving = 2 log(2)^2 = {2*log(2)**2:.12f}")


def check_reciprocity():
    """验证证明稿式 (9) 的有理相位差为整数，覆盖非互素的 u,v。"""
    count = mixed = 0
    for u in range(2, 161):
        for v in range(1, u):
            g = gcd(u, v)
            a, b = u // g, v // g
            g1, g2 = 1, g
            while (factor := gcd(b, g2)) > 1:
                g1 *= factor
                g2 //= factor
            m, j = g1 * b, g2 * a
            assert gcd(m, j) == 1
            for d in divisors(a - b):
                if gcd(d, g) != 1:
                    continue
                ell = (a - b) // d
                phase = (Fraction(1, u * d) - Fraction(pow(j*d, -1, g1), g1)
                         + Fraction(ell * pow(m, -1, j), j)
                         - Fraction(pow(g1*d, -1, g2) * pow(b, -1, g2), g2))
                assert (phase - Fraction(pow(u, -1, d), d)).denominator == 1
                count += 1
                mixed += g1 > 1 and g2 > 1
    assert mixed > 0
    print(f"reciprocity cases={count}, including g1,g2>1 cases={mixed}")


def check_vaughan():
    """核验续稿 (19)，包括三个不等的切点对及所有卷积重数。"""
    count = 0
    for n in range(1, 501):
        for u, v in ((2, 3), (3, 2), (5, 7)):
            value = Fraction(exp_lambda(n) if n <= v else 1)
            for d in divisors(n):
                if d <= u:
                    value *= Fraction(n // d) ** mu(d)
                for ell in divisors(n // d):
                    a = int(d > u and ell > v) - int(d <= u and ell <= v)
                    value *= Fraction(exp_lambda(ell)) ** (a * mu(d))
            assert value == exp_lambda(n), (n, u, v)
            count += 1
    print(f"Vaughan identities={count}")


def check_endpoint():
    """逐 m 检查反向切分，尚未剔除非单位。log(q) 的指数以有理数表示。"""
    cases = 0
    for m in range(1, 251):
        for limit in range(1, m + 1):
            left = exp_lambda(m) ** (mu(m) ** 2)
            first = second = Fraction(1)
            for q in divisors(m):
                if q <= limit:
                    first *= Fraction(q) ** (mu(q) * mu(m))
            for k in divisors(m):
                if m > limit * k:
                    squarefree = sum(mu(b) for b in divisors(m) if m % (b*b) == 0)
                    second *= Fraction(m // k) ** (mu(k) * squarefree)
            assert left == first * second, (m, limit)
            cases += 1
    print(f"reverse-cut identities={cases}")


def check_divisor_selection():
    """在小整数窗口内，将首个子集加最短前缀与逐约数筛选比对。"""
    count = hits = 0
    for k in range(1, 2001):
        if not mu(k):
            continue
        for low, high, z in ((3, 9, 2), (8, 32, 3), (14, 85, 5), (27, 218, 7)):
            assert z * low < high
            count += 1
            large = tuple(p for p in factors(k) if p > z)
            small = tuple(p for p in factors(k) if p <= z)
            smooth = 1
            for p in small:
                smooth *= p
            big_products = []
            for size in range(len(large) + 1):
                for subset in combinations(large, size):
                    product = 1
                    for p in subset:
                        product *= p
                    big_products.append(product)
            base = next((b for b in big_products if b <= high and b*smooth >= low), None)
            candidates = [a for a in divisors(k) if low <= a <= high]
            assert (base is not None) == bool(candidates)
            if base is None:
                continue
            hits += 1
            selected = base
            for p in small:
                if selected >= low:
                    break
                selected *= p
            admitted = []
            for a in candidates:
                t1 = gcd(a, smooth)
                t2 = smooth // t1
                p1 = max(factors(t1), default=1)
                p2 = min(factors(t2), default=z+1)
                if a // t1 == base and p1 < p2 and (t1 == 1 or a // p1 < low):
                    admitted.append(a)
            assert admitted == [selected], (k, low, high, z, admitted, selected)
    print(f"divisor-window cases={count}, nonempty and uniquely selected={hits}")


def check_frequency_form():
    """以数值离散 Fourier 变换核对续稿 (35)，含反演符号与移动截点。"""
    count = 0
    nonzero = 0
    worst = 0.0
    for N in (26, 32, 38, 44, 50):
        for q in range(1, 9):
            if gcd(q, N) != 1 or not mu(q):
                continue
            for K in (1, 2, 4, 8, 16):
                if q * K >= N:
                    continue
                P = 4*K
                roots = [exp(2j*pi*i/P) for i in range(P)]
                # 用支撑于 [K,2K) 的硬截断代替 w。验证离散恒等式即可。
                A = [sum(mu(u)*roots[-a*u % P] for u in range(K, 2*K)
                         if gcd(u, q*N) == 1) for a in range(P)]
                for y in (N//3, 2*N//3, N-1):
                    ks = [k for k in range(K, 2*K) if 1 <= N-q*k <= y]
                    # 人工改变大小阈值，令两个分支在小样本上都能出现。
                    direct = sum(mu(q*k) * sum(mu(h) for h in divisors(N-q*k)
                                                 if h > 2 and (h > 7 or (q < 5 and k % 3)))
                                 for k in ks if gcd(k, N) == 1)
                    B = [0j]*P
                    for h in range(3, N):
                        if gcd(h, q*N) != 1 or not mu(h):
                            continue
                        shift = (N * pow(q, -1, h)) % h
                        for k in ks:
                            if h <= 7 and (q >= 5 or k % 3 == 0):
                                continue
                            value = (mu(h)/h)*sum(exp(2j*pi*j*(shift-k)/h)
                                                  for j in range(h))
                            for a in range(P):
                                B[a] += value*roots[a*k % P]
                    recovered = mu(q)*sum(a*b for a, b in zip(A, B))/P
                    err = abs(direct-recovered)
                    assert err < 1e-9, (N, q, K, y, direct, recovered)
                    worst = max(worst, err)
                    count += 1
                    nonzero += direct != 0
    print(f"Fourier reconstructions={count}, nonzero values={nonzero}, max error={worst:.2e}")


def main():
    for n in range(1, 120):
        assert exp_lambda(n) * exp_P(n, 0, n) == 1
    pairs = prefixes = products = 0
    for N in range(10, 121, 2):
        for q in range(1, N):
            # q ≤ N^0.65，使用整数比较。
            if q ** 20 > N ** 13:
                break
            if gcd(q, N) != 1:
                continue
            products += check_pair(N, q)
            pairs += 1
            prefixes += N - 1
    print(f"even N=56, (N,q)={pairs}, (N,q,k)={products}, "
          f"positive integer y cases={prefixes}, Lambda checks=119")
    check_cut()
    check_reciprocity()
    check_vaughan()
    check_endpoint()
    check_divisor_selection()
    check_frequency_form()


if __name__ == "__main__":
    main()
