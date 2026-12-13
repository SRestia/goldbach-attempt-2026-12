"""Fixed-N divisor sampling. In-memory only. Run with python -B audit.py."""
import os
os.environ["OMP_NUM_THREADS"] = "1"
import math
from collections import defaultdict
import numpy as np


def factors(n, sp):
    out = []
    while n > 1:
        p = int(sp[n]) or n
        out.append(p)
        n //= p
    return out


def cutoff(x, h):
    t = (0.5-x)/h-1
    if t <= 0:
        return 0.
    if t >= 1:
        return 0.5-x
    return (0.5-x)/(1+math.exp(min(700., 1/t-1/(1-t))))


def audit(n, h=.04):
    L = math.log(n)
    z = math.exp(.35*L**.8)
    sp = np.zeros(n+1, np.int32)
    for i in range(math.isqrt(n), 1, -1):
        sp[i*i::i] = i
    ms = np.arange(3, n//2, 2, dtype=np.int32)
    a, b = sp[ms], sp[n-ms]
    ms = ms[((a == 0) | (a > z)) & ((b == 0) | (b > z))]
    del a, b
    rng = np.random.default_rng(4100+n)
    stats = defaultdict(lambda: np.zeros((5, L.__ceil__()*2)))
    cells = defaultdict(lambda: np.zeros(5))
    # W, lambda(r/d), lambda(m), random(r)*lambda(d), lambda(m) restricted to j=0
    pair = 0
    for m0 in ms:
        m = int(m0)
        r = n-m
        fm, fr = factors(m, sp), factors(r, sp)
        prime = len(fm) == 1
        pair += int(prime and len(fr)==1)
        noise = 2*int(rng.integers(2))-1
        ds = [(1,1)]
        for p in set(fr):
            ds += [(p*d,-s) for d,s in ds if p*d < r**(.5-h)]
        for d,s in ds:
            j = d.bit_length()-1
            f = cutoff(math.log(d)/math.log(r),h)
            if not f:
                continue
            v = f*np.array([1, s*(-1)**len(fr), (-1)**len(fm), noise*s,
                            (-1)**len(fm) if not j else 0])
            stats["total"][:,j] += v*math.log(m)
            if prime:
                stats["prime"][:,j] += v*math.log(m)
                if len(fr)==len(set(fr)):
                    stats["sqfree"][:,j] += v*math.log(m)
            else:
                for p in fm:
                    w = v*math.log(p)
                    if p <= math.sqrt(n/2**j)*n**(-h/4):
                        stats["small"][:,j] += w
                    else:
                        stats["large"][:,j] += w
                        cells[j,p] += w
    err = abs(stats["total"]-stats["prime"]-stats["small"]-stats["large"]).max()
    assert err < 1.e-5
    big = stats["large"]
    W = big[0].sum()
    print(f"N={n} z={z:.3f} pairs={pair} W={W:.3f} cells={len(cells)} "
          f"err={err:.2g} threshold={L**(-.8):.5f} Dsq/W={abs(stats['sqfree'][1]).sum()/W:.5f}")
    for k in [1,2,3,4]:
        def energy(data):
            return math.fsum(v[k]**2/v[0] for v in data if v[0])/W
        dy = defaultdict(lambda: np.zeros(5))
        for (j,p),v in cells.items():
            dy[j,p.bit_length()] += v
        out = [abs(stats[t][k]).sum()/W for t in ("prime","total","small","large")]
        out += [energy(big.T),energy(dy.values()),energy(cells.values())]
        print(["","true","lock","rand","j0lock"][k], *(f"{u:.6f}" for u in out))
    print(flush=True)


if __name__ == "__main__":
    for n in (500000,2000000,8000000,7999998,32000000):
        audit(n)
