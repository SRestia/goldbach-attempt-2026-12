"""有限验证 05 式 (4) 至 (8)。全部使用整数，无需联网或第三方库。"""
from collections import defaultdict, Counter
from fractions import Fraction
from math import gcd


def check(N, A, C, cap=0):
    def units(lo, hi):
        return [v for v in range(lo, hi) if gcd(v, N) == 1]
    left = units(N // (4 * A), N // A)
    right = units(N // (4 * C), N // C)
    alphas = units(A, 2 * A)
    gammas = units(C, 2 * C)
    right_set = set(right)
    # 直接构图及按中间顶点收集入边
    edge = Counter()
    adj = defaultdict(list)
    for x in left:
        for a in alphas:
            r = N - a * x
            for c in gammas:
                y, rem = divmod(r, c)
                if not rem and y in right_set:
                    edge[x, y] += 1
                    adj[y].append((x, a, c))
    # 独立计算稀疏 KK^t
    powers = Counter()
    for y, rows in adj.items():
        support = sorted({x for x, _, _ in rows})
        for x in support:
            for z in support:
                powers[x, z] += edge[x, y] * edge[z, y]
    trace = sum(v * v for v in powers.values())
    # 两步映射相交
    paths = defaultdict(list)
    for y, rows in adj.items():
        for x, a, c in rows:
            for z, b, d in rows:
                paths[x, z].append((a, b, c, d, y))
    diag_zero, diag_nonzero, cross = 0, 0, 0
    ks = Counter()
    for (x, z), words in paths.items():
        for a, b, c, d, y in words:
            r = Fraction(a * d, b * c)
            s = Fraction(c - d, b * c)
            assert z == r * x + s * N
            for aa, bb, cc, dd, w in words:
                k, rem = divmod(a*d*bb*cc-aa*dd*b*c, N)
                T = (cc-dd)*b*c-(c-d)*bb*cc
                assert not rem and k*x == T
                if k:
                    assert T % k == 0
                    assert y*c == N-a*(T//k)
                    assert w*cc == N-aa*(T//k)
                    assert z*bb == N-dd*w
                    cross += 1
                    ks[k] += 1
                else:
                    U, V, W = a*d, b*c, c-d
                    assert (W*aa+U)*(V-W*bb) == U*V
                    if W:
                        diag_nonzero += 1
                    else:
                        diag_zero += 1
    assert trace == diag_zero + diag_nonzero + cross
    assert all(ks[j] == ks[-j] for j in ks)
    size = len(left) * len(right)
    edges = sum(edge.values())
    assert trace * size**2 >= edges**4
    print(N, A, C, len(left), len(right), edges, trace, diag_zero,
          diag_nonzero, cross, len(ks), max(ks, default=0))
    # 对最小例再独立从全部八个短标签生成，检查反向等价
    if cap:
        slopes = defaultdict(list)
        for a in alphas:
            for b in alphas:
                for c in gammas:
                    for d in gammas:
                        key = (a*d*pow(b*c, -1, N)) % N
                        slopes[key].append((a*d, b*c, c-d, a, b, c, d))
        by_short = 0
        left_set = set(left)
        for bucket in slopes.values():
            for U, V, W, a, b, c, d in bucket:
                for U2, V2, W2, aa, bb, cc, dd in bucket:
                    k, rem = divmod(U*V2-U2*V, N)
                    assert not rem
                    if not k:
                        continue
                    x, rem = divmod(W2*V-W*V2, k)
                    if rem or x not in left_set:
                        continue
                    y, rem = divmod(N-a*x, c)
                    if rem or y not in right_set:
                        continue
                    w, rem = divmod(N-aa*x, cc)
                    if rem or w not in right_set:
                        continue
                    z, rem = divmod(N-d*y, b)
                    if rem or z not in left_set:
                        continue
                    assert z*bb+dd*w == N
                    by_short += 1
        assert by_short == cross


print("N A C |X| |Y| edges trace slopeSameZeroShift slopeSameOther slopeDistinct nk maxk")
for N, A, C in [(1022, 11, 14), (1802, 16, 18), (2048, 15, 17),
                (3002, 20, 22), (6426, 24, 26), (8192, 26, 31)]:
    check(N, A, C, cap=(N < 4000))
