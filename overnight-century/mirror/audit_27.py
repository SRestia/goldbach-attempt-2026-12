"""复核 27 §6 分拆系数和最小间隔，使用整数及有理数。"""
from collections import Counter
from fractions import Fraction as Q
from math import factorial


def set_partitions(n):
    if not n:
        yield ()
        return
    for blocks in set_partitions(n - 1):
        yield blocks + ((n - 1,),)
        for i, block in enumerate(blocks):
            yield blocks[:i] + (block + (n - 1,),) + blocks[i + 1:]


target = {(1, 3): -6, (3, 2): 6, (4, 1): 24, (5, 1): 150, (7, 0): 930}
for n in range(1, 8):
    for g in range(n + 1):
        counts = Counter()
        all_counts = Counter()
        for partition in set_partitions(n):
            j = len(partition)
            a = sum(len(block) == 1 and block[0] < g for block in partition)
            all_counts[j] += 1
            if (a, j - a) in target:
                counts[j] += 1
        log_weight = lambda d: sum(
            (-1) ** (j - 1) * factorial(j - 1) * value for j, value in d.items()
        )
        assert log_weight(all_counts) == int(n == 1)
        if n < 4 or g + 2 * (n - g) > 7 or g == n < 7:
            continue
        value = log_weight(counts)
        assert value == target.get((g, n - g), 0), (g, n - g, counts, value)
        print(g, n - g, *(counts[j] for j in range(4, 8)), value)

# §6 所用线性不等式在 tau 的两个端点核算，pi 取最坏值 tau。
for t in (Q(1, 7), Q(1, 6)):
    c = (1 - t) / 3
    assert 2 * c - 3 * t >= Q(1, 18)
    assert 4 * c - 1 >= Q(1, 9)
    assert 2 * c - t - (Q(1, 2) - t) >= Q(1, 18)
    assert Q(3, 2) * c - (Q(1, 2) - t) >= Q(1, 14)
    assert c - t + 2 * c > Q(1, 2)
    assert Q(5, 2) * c > Q(1, 2)
    assert Q(9, 2) * c - t > 1
print("all exact checks passed")
