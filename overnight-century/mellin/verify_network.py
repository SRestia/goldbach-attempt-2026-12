"""M5 有限层递推的整数上界。只用整数，所有除法向上取整。"""

from fractions import Fraction


def ceiling(numerator, denominator):
    return (numerator + denominator - 1) // denominator


def majorant(units, scale):
    if 2 * units >= scale:
        return 4 * units
    return ceiling(scale * scale, scale - units)


def main():
    depth = 8
    mesh = 5000
    scale = 10**14
    current = [0] * (mesh + 1)
    print(f"{depth=} {mesh=} {scale=}")
    for layer in range(depth, 0, -1):
        following = [0] * (mesh + 1)
        total = weighted = 0
        for i in range(1, mesh + 1):
            value = majorant(current[i], scale)
            weighted += 2 * total + value
            total += value
            following[i] = ceiling(layer * weighted, 2 * mesh**2)
        current = following
        print(f"F_{layer}(1) <= {current[-1]}/{scale}")

    tail = Fraction(1, 2)
    for k in range(1, depth + 1):
        tail *= Fraction(2, 2 * k + 1)
    tail /= 1 - Fraction(2, 2 * depth + 3)
    bound = Fraction(current[-1], scale) + tail
    print(f"tail <= {tail}")
    print(f"total <= {bound}")
    assert bound < Fraction(707, 1000)


if __name__ == "__main__":
    main()
