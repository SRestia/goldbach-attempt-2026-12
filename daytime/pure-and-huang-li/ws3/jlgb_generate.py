"""Generate the finite witnesses. The solver proposes, jlgb_verify.py checks."""
import json
import math
from pathlib import Path

import numpy as np
from scipy.optimize import linprog, milp, Bounds, LinearConstraint
from scipy.sparse import csc_matrix, vstack
from jlgb_search import primes


def make_8552():
    N = 8552
    D = math.isqrt(N)
    x = np.arange(3, N//2, 2)
    y = N-x
    p = np.array(primes(N), dtype=np.int32)
    a, b = p[x], p[y]
    t = a*b
    div = list(range(1, D+1, 2))
    A = {d: (x % d == 0).astype(np.int32) for d in div}
    B = {d: (y % d == 0).astype(np.int32) for d in div}
    pairs = [(d,e) for d in div for e in div if d <= e]
    X = csc_matrix(np.stack([A[d]*B[e] + B[d]*A[e] for d,e in pairs]))
    Y = csc_matrix(np.stack([a*B[d]+b*A[d] for d in div]))
    data = {}
    for name in ['omit7', 'omit5', 'threshold', 'box_count', 'box_all', 'two_rows']:
        ds = div[:1] if name == 'box_count' else div
        omit = {'omit7':7, 'omit5':5, 'two_rows':3}.get(name)
        keep = [name.startswith('box') or d*e < 105 or
                (d*e == 105 and d != omit) for d,e in pairs]
        M = vstack([Y[:len(ds)], X[keep]], format='csc')
        truth = np.ones(len(t))
        if name in ('two_rows','box_all'):
            res = linprog(t, A_eq=M, b_eq=M@truth, bounds=(0,2), method='highs-ds')
            if not res.success:
                raise RuntimeError(res.message)
            scale = 4 if name == 'two_rows' else 2
            z = np.rint(scale*res.eqlin.marginals).astype(np.int64)
            labels = [(0,d) for d in ds] + [k for k,u in zip(pairs,keep) if u]
            data[name] = [[d,e,int(w)] for (d,e),w in zip(labels,z) if w]
            assert sum(abs(scale*t-z@M)) == (296 if scale==4 else 0)
        else:
            L = vstack([M, csc_matrix(t[None,:])])
            target = L@truth
            target[-1] = int(name == 'threshold')
            r = milp(np.zeros(len(t)), integrality=1, bounds=Bounds(0,2),
                     constraints=LinearConstraint(L,target,target))
            if not r.success:
                raise RuntimeError(r.message)
            w = r.x.round().astype(int)
            assert np.all(L@w == target)
            data[name] = ''.join(map(str,w))
    return data


if __name__ == '__main__':
    # The entries for the two larger centres are sparse solutions found by
    # minimising the number of changes with a unit drop in the target.
    data = {'8552':make_8552(),
            '27908':{'plus':[31,301,5033,8797,9067,11407,12499,13291],
                     'minus':[61,1875,3901,5491,5887,6931,7999,11377]},
            '32768':{'plus':[187,217,473,817,5047,5925,7387,10231,12577,
                             14767,14953,15615,16357],
                     'minus':[559,1231,1335,4237,8371,9247,10963,13027,14093,
                              15997,16099,16249,16313]}}
    Path(__file__).with_name('jlgb_witnesses.json').write_text(
        json.dumps(data,separators=(',',':'))+'\n', encoding='utf-8')
