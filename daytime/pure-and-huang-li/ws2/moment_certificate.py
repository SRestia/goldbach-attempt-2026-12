"""Construct and check a rational table for the two-endpoint moment experiment."""
from collections import Counter, defaultdict
from fractions import Fraction as Q
from math import isqrt, lcm, log
import json
import numpy as np
from primitive_parity import ordinary_sieve, primitive_mask


def certify(n, modulus=96):
    prime = ordinary_sieve(n)
    raw, _ = primitive_mask(n)
    assert np.array_equal(raw, prime)
    omega = np.zeros(n+1, dtype=np.int16)
    squarefree = np.ones(n+1, dtype=bool)
    for p in map(int, np.flatnonzero(prime)):
        omega[p::p] += 1
        if p*p <= n:
            squarefree[p*p::p*p] = False
    x = np.arange(2, n//2+1)
    y = n-x
    assert np.all(((omega[x] == 1) & squarefree[x]) == prime[x])
    assert np.all(((omega[y] == 1) & squarefree[y]) == prime[y])
    direct = int(np.sum(prime[x]*prime[y]))
    # The full moment uses all non-perfect-powers, including numbers like 12.
    powers = np.zeros(n+1, dtype=bool)
    for a in range(2, isqrt(n)+1):
        q = a*a
        while q <= n:
            powers[q] = True
            q *= a
    allowed = ~(powers[x] | powers[y])
    poly = np.bincount((omega[x]+omega[y]-2)[allowed]).tolist()
    assert poly[0] == direct
    ratios = {}
    for scale in (0.1, 0.5, 1.0):
        t = scale/log(log(n))
        ratios[str(scale)] = sum(v*t**i for i,v in enumerate(poly) if i)/direct
    # Only squarefree records with odd x and y and 3 not dividing y change.
    # Here the complete small part of x is either 1 or 3.
    sel = squarefree[x] & squarefree[y] & (x % 2 == 1) & (y % 3 != 0)
    x, y = x[sel], y[sel]
    hist = Counter(zip((x % modulus).tolist(), (1+2*(x % 3 == 0)).tolist(),
                       omega[x].tolist(), omega[y].tolist()))
    pp = {(r,s): c for (r,s,i,j),c in hist.items() if i == j == 1}
    assert sum(pp.values()) == direct
    # Each key is (residue, 3-part, omega(x), omega(y)).
    delta = {}
    coeff = {2:Q(3,2), 3:Q(-1,2)}
    for (r,s), count in pp.items():
        delta[r,s,1,1] = Q(-1)
        for i, u in coeff.items():
            delta[r,s,i,1] = u*count/hist[r,s,i,1]
            if s != 1:
                continue
            delta[r,s,1,i] = u*count/hist[r,s,1,i]
            for j, v in coeff.items():
                delta[r,s,i,j] = -u*v*count/hist[r,s,i,j]
    assert all(hist[k] > 0 for k in delta)
    assert all(v == -1 if i == j == 1 else abs(v) < 1
               for (r,s,i,j),v in delta.items())
    # Check integer residuals after clearing every denominator, independently
    # of the interpolation equations. Untouched records have zero residual.
    den = lcm(*(v.denominator for v in delta.values()))
    residual = defaultdict(int)
    for (r,s,i,j), count in hist.items():
        diff = delta.get((r,s,i,j), Q(0)) * den
        assert diff.denominator == 1
        if i == j == 1:
            assert den + int(diff) == 0
        for a in (1,2):
            for b in (1,2):
                t = int(diff)*count*(a**(i-1))*(b**(j-1))
                for mode,flag in enumerate((1, int(i==1 and s==1), int(j==1))):
                    residual[r,s,a,b,mode] += t*flag
    assert not any(residual.values())
    radius = max(abs(v) for (r,s,i,j), v in delta.items() if i*j > 1)
    odd = sum(c%2 for c in pp.values())
    assert not odd or den%2 == 0
    table = [[r,s,i,j,hist[r,s,i,j],str(Q(1)+v)] for (r,s,i,j),v in sorted(delta.items())]
    return dict(N=n, D=3, W=modulus, before=direct, after=0,
                Z_coefficients_ascending=poly, contamination_over_R_at_scale=ratios,
                pp_classes=len(pp), odd_classes=odd,
                max_change_off_pp=str(radius), common_denominator=str(den),
                equations_checked=len(residual),
                max_absolute_integer_residual=max(map(abs,residual.values())),
                columns=["x_mod_W","small_part_x","omega_x","omega_y","count","weight"],
                default_weight="1",
                filter="x<=y, x+y=N, x and y squarefree, x odd, y not divisible by 3",
                changed_cells=table)


if __name__ == "__main__":
    print(json.dumps([certify(n) for n in (584778, 1048576)], separators=(",",":")))
