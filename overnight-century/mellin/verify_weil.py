"""M38 的有限核对。核公式用复浮点，幺幂轨道和再作整数核对。"""
from itertools import product
from math import gcd
import numpy as np


def check(p, d, sign):
    q = p**d
    units = [x for x in range(q) if x % p]
    x, y = np.indices((q, q)).reshape(2, -1)
    z = np.exp((2j*np.pi/q) * np.arange(q))
    if sign == -1:
        u, v = ((-1, 1) if p == 2 else
                (0, -next(x for x in range(2, p)
                          if pow(x, (p-1)//2, p) != 1)))

    def norm(a, b):
        return a*b % q if sign == 1 else (a*a+u*a*b+v*b*b) % q

    def mult(a, b):
        if sign == 1:
            return (a*x % q)*q + b*y % q
        return ((a*x-v*b*y) % q)*q + (b*x+a*y+u*b*y) % q

    s = norm(x, y)
    b0 = (norm(x[:, None]+x, y[:, None]+y)-s[:, None]-s) % q
    W = (sign**d / q) * z[b0]
    U = np.array([z[c*s % q] for c in range(q)])
    H = {a: (a*x % q)*q + (a*y % q) for a in units}
    V = [W @ (U[-c, :, None] * W.T.conj()) for c in range(q)]
    np.testing.assert_allclose(W@W, np.eye(q*q)[H[q-1]], atol=1e-10)

    for t in units:
        a = (-pow(t, -1, q)) % q
        np.testing.assert_allclose(W @ (U[t, :, None]*W),
                                   U[a, :, None] * W[H[a]] * U[a],
                                   atol=1e-10)
    for b, c in product(range(q), repeat=2):
        r = (1+b*c) % q
        if r % p == 0:
            continue
        ri = pow(r, -1, q)
        np.testing.assert_allclose(U[b, :, None]*V[c],
                                   V[c*ri % q][:, H[ri]] * U[b*ri % q],
                                   atol=1e-10)
    torus = [(a, b) for a, b in product(range(q), repeat=2)
             if norm(a, b) == 1]
    assert len(torus) == (q//p)*(p-sign)
    identity = (1, 1) if sign == 1 else (1, 0)
    kernel = [(a, b) for a, b in torus
              if (a-identity[0]) % (q//p) == (b-identity[1]) % (q//p) == 0]
    primitive = (x % p != 0) | (y % p != 0)
    for t in range(q):
        expected = q + sign*(q//p) if t == 0 else (
            sign*(q//p) if t % (q//p) == 0 else 0)
        counts = np.bincount(t*s[primitive] % q, minlength=q)
        counts[0] -= expected * len(torus)
        # 对应多项式被 Φ_{p^d} 整除。
        assert np.all(counts.reshape(p, -1) == counts[:q//p])

    # 逐个群元求原始特征平均迹。
    ret = {}
    indices = [mult(a, b) for a, b in kernel]
    m = len(torus) - len(torus)//len(kernel)
    for a, b, c, e in product(range(q), repeat=4):
        if (a*e-b*c) % q != 1:
            continue
        if c % p:
            ci = pow(c, -1, q)
            R = U[a*ci % q, :, None] * W[H[q-ci]] * U[e*ci % q]
        else:
            ai = pow(a, -1, q)
            R = V[c*ai % q][:, H[ai]] * U[b*ai % q]
        tr = (np.trace(R)-sum(np.trace(R[i]) for i in indices)/len(indices))/m
        ret[(a, b, c, e)] = tr
    return ret


for p, d in [(3, 1), (2, 2), (5, 1), (7, 1), (2, 3), (3, 2)]:
    q = p**d
    split = check(p, d, 1)
    field = check(p, d, -1)
    mass = 0
    support = 0
    for g in split:
        w = (split[g]+field[g])/(2*q)
        mass += abs(w)**2
        support += int(abs(w) > 1e-10)
        a, b, c, e = g
        if g == (1, 0, 0, 1):
            assert abs(w-1) < 1e-10
        elif c == 0 and a == e == 1:
            assert abs(w) < 1e-10
        if d >= 2:
            h = q//p
            if gcd(gcd(a-1, e-1), gcd(b, c)) % h:
                assert abs(w) < 1e-10
            else:
                X = ((a-1)//h, b//h, c//h, (e-1)//h)
                values = [np.exp((2j*np.pi/p)*(x0*X[0]+x1*X[2]+x2*X[1]))
                          for x0, x1, x2 in product(range(p), repeat=3)
                          if (x0**2+4*x1*x2) % p]
                assert abs(w-np.mean(values)) < 1e-10
    print(f"q={q}, |G|={len(split)}, support={support}, squared mass={mass:.9f}")
