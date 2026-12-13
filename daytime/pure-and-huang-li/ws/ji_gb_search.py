"""Generate the two finite extremizers, a dual witness and an upper-prime mask.

Run in this directory with Python -B ji_gb_search.py.  The independent
verifier ji_gb_verify.py does not import this file, NumPy or SciPy.
"""
import json
import math
from fractions import Fraction
from pathlib import Path

import numpy as np
from scipy.optimize import linprog
from scipy.sparse import coo_matrix

N = 2**18
OUT = Path(__file__).with_name("ji_gb_certificates.json")


def solve(cut, forbid, n=N, upper=False):
    sieve = np.ones(n + 1, dtype=bool)
    sieve[:2] = False
    for q in range(2, math.isqrt(n) + 1):
        if sieve[q]:
            sieve[q*q::q] = False
    # Variables indexed by p increasing.  Group identical columns.
    bs = n - np.flatnonzero(sieve)
    if upper:
        bs = bs[bs < n//2]
    lookup = np.full(n + 1, -1)
    lookup[bs] = np.arange(len(bs))
    divisors = [[] for _ in bs]
    for d in range(1, cut + 1):
        hit = lookup[d::d]
        for j in hit[hit >= 0]:
            divisors[j].append(d - 1)
    groups = {}
    rhs = np.zeros(cut)
    for i, (b, ds) in enumerate(zip(bs, divisors)):
        rhs[ds] += 1
        if forbid and sieve[b]:
            continue
        key = (bool(sieve[b]), tuple(ds))
        groups.setdefault(key, []).append(i)
    rr, cc = zip(*[(d, j) for j, (_, ds) in enumerate(groups) for d in ds])
    A = coo_matrix((np.ones(len(cc)), (rr, cc)), (cut, len(groups))).tocsc()
    sizes = np.array([len(ix) for ix in groups.values()])
    cost = np.array([int(isprime) for isprime, ds in groups])
    lp = linprog(cost, A_eq=A, b_eq=rhs, bounds=np.array([sizes*0, 2*sizes]).T,
                 method="highs-ipm")
    if not lp.success:
        raise ArithmeticError(lp.message)
    # Floating point is only used to suggest a rational certificate.
    if upper:
        # Recover the rational basic solution on the fractional columns.
        # The choice of independent rows is numerical. The solve is exact.
        from scipy.linalg import qr
        from flint import fmpz_mat
        mask = abs(lp.x-lp.x.round()) > 1e-7
        columns = A[:, mask].toarray()
        new_rhs = rhs - A[:, ~mask] @ lp.x[~mask].round()
        rows = qr(columns.T, mode="economic", pivoting=True)[2][:sum(mask)]
        basis = fmpz_mat(columns[rows, :].astype(int).tolist())
        sol = basis.solve(fmpz_mat(new_rhs[rows].astype(int).reshape(-1, 1).tolist()))
        den = math.lcm(*(int(x.q) for x in sol.entries()))
    else:
        den = math.lcm(*(Fraction(float(x)).limit_denominator(10**6).denominator
                         for x in lp.x))
    nums = [0]*len(bs)
    for amount, ix in zip(lp.x, groups.values()):
        low, rem = divmod(round(float(amount)*den), len(ix))
        for k, i in enumerate(ix):
            nums[i] = low + int(k < rem)
    assert min(nums) >= 0 and max(nums) <= 2*den
    for d in range(1, cut+1):
        assert sum(nums[int(j)]-den for j in lookup[d::d] if j >= 0) == 0
    value = sum(a for a, b in zip(nums, bs) if sieve[b])
    assert value == (0 if forbid else 6)*den
    record = dict(D=cut, denominator=den, numerators_in_prime_order=nums)
    if not forbid:
        dual = [round(float(x)) for x in lp.eqlin.marginals]
        scores = [sum(dual[d] for d in ds) for ds in divisors]
        assert sum(scores) - 2*sum(max(s-int(sieve[b]), 0)
                                   for s, b in zip(scores, bs)) == 6
        record["dual_in_divisor_order"] = dual
    print("D", cut, "denominator", den, "optimal mass", value // den)
    return record


if __name__ == "__main__":
    data = dict(N=N, cases=[solve(650, True), solve(651, False)])
    data["upper_primes"] = dict(N=2**20, **solve(1024, True, 2**20, upper=True))
    OUT.write_text(json.dumps(data, separators=(",", ":"))+"\n", encoding="utf-8")
