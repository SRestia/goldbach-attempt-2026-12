"""独审 I10。逐元素检查调换截断因子后的负对数、两层等式及剩余三素数质量。"""
from collections import Counter
from math import lcm


def examine(y, z):
    high = y**3 - 1
    low = 2*y*y*z
    assert z*z > y and high >= low
    smallest = list(range(high+1))
    for p in range(2, high+1):
        if smallest[p] != p:
            continue
        for n in range(p*p, high+1, p):
            if smallest[n] == n:
                smallest[n] = p
    factors = [()] * (high+1)
    mu = [0, 1] + [0] * (high-1)
    for n in range(2, high+1):
        p = smallest[n]
        v = n//p
        mu[n] = -mu[v] if v%p else 0
        factors[n] = factors[v] + (p,)

    # 截断 μ 后对 1 卷积，B² 再直接二重卷积。
    B = [0]*(high+1)
    for u in range(1, y+1):
        for n in range(u, high+1, u):
            B[n] -= mu[u]
    B[1] += 1
    assert all(x == 0 for x in B[:y+1])
    F = [0]*(high+1)
    for j in range(y+1, high//(y+1)+1):
        for k in range(y+1, high//j+1):
            F[j*k] += B[j]*B[k]

    # 容斥多项式 D(μ) = sum_j (δ - V)^(*j)/j，公分母避免浮点误差。
    hmax = high.bit_length()-1
    common = lcm(*range(1, hmax+1))
    D = [0]*(high+1)
    coeff = [0]*(high+1)
    coeff[1] = 1
    for j in range(1, hmax+1):
        new = [0]*(high+1)
        for v in range(2, y+1):
            if not mu[v]:
                continue
            for i in range(1, high//v+1):
                new[i*v] -= mu[v]*coeff[i]
        for n, value in enumerate(new):
            D[n] += (common//j)*value
        coeff = new

    counts = Counter()
    wrong = 0
    for n in range(2, high+1):
        P = factors[n]
        ell = (common//len(P)) if P[0] == P[-1] else 0
        assert D[n]-common*B[n]-(common//2)*F[n] == ell
        if n < low:
            continue
        if B[n] != -sum(mu[n//v] for v in range(1, y+1) if n%v == 0):
            wrong += 1
        if P[0] > y:
            assert D[n] == 0
            continue
        if P[2] <= z or n//(P[1]*P[2]) > y:
            counts["paired"] += 1
            continue
        if len(P) == 3:
            mult = {1: 1, 2: 3, 3: 6}[len(set(P))]
            assert 3*D[n] == common*mult
            counts["triple"] += 1
        else:
            assert D[n] == 0
            counts["killed"] += 1

    print("y", y, "z", z, "window", low, high, "old B mismatch", wrong,
          "new identities checked", high-1, *sorted(counts.items()))


if __name__ == "__main__":
    examine(25, 6)
    examine(40, 7)
    examine(72, 9)
    examine(110, 11)

