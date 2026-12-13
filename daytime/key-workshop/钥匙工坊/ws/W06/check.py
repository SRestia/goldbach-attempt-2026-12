"""W06. Finite diagnostic with fixed sieve cutoff 7, natural logarithms."""
import os
os.environ['OMP_NUM_THREADS'] = '1'
import math
import sys
import numpy as np

def run(power):
    x = 2**power
    ns = [x+2*i for i in range(64)] + [x+(-x)%210, x+(-x)%2310]
    top = max(ns)
    sp = np.zeros(top+1, np.int32)
    for r in range(2, math.isqrt(top)+1):
        if sp[r] == 0:
            row = sp[r*r::r]
            row[row==0] = r
    sp[:2] = 1
    primes = np.flatnonzero(sp==0)
    qmod = math.ceil(math.log(x)**3)
    m = np.flatnonzero((sp>7) | (sp==0))
    m = m[m>7]
    q = sp[m]
    residue = q % qmod
    lm = np.log(m)
    rng = np.random.default_rng(601)
    records = []
    ratios = []
    for n in ns:
        kappa = math.prod(r/(r-1)*(1 if n%r==0 else (r-2)/(r-1)) for r in (2,3,5,7))
        p = primes[primes<n]
        partner = sp[n-p]==0
        size = m.searchsorted(n)
        left = n
        keep = np.ones(size, dtype=bool)
        while left>1 and "--uncorrected" not in sys.argv:
            r = int(sp[left]) or left
            if r>7:
                kappa *= r/(r-1)
                keep &= (m[:size]%r!=0)
            while left%r==0:
                left //= r
        a = m[:size][keep]
        logs = lm[:size][keep]
        b = n-a
        ids = residue[:size][keep]
        mask = q[:size][keep]==0
        counts = np.bincount(ids[~mask], minlength=qmod)
        B = counts>0
        true = (sp==0).astype(float)
        half = np.zeros(top+1)
        half[p] = 2*rng.integers(2,size=len(p))
        avoid = half.copy()
        lo = p[partner & (2*p<n)]
        avoid[n-lo] = 2-avoid[lo]
        avoid[p[2*p==n]] = 0
        assert not (avoid[p]*avoid[n-p]).any()
        row = []
        for u in (true,half,avoid):
            y = (u[b]*np.log(b)/kappa-1)*logs
            d = np.bincount(ids[~mask],weights=y[~mask],minlength=qmod)
            if u is true:
                t = b[~mask] + q[:size][keep][~mask]
                assert ((t<n) & (t%2==0)).all()
                F = np.bincount(t,weights=y[~mask])
                assert abs(F.sum()-d.sum()) < 1e-6*n
                ratios.append((F>1).sum()*math.log(2*x)**3/(.365*n*math.log(7)))
            E = (d[B]**2/counts[B]).sum()
            star = ((1-u[a[mask]])*y[mask]).sum()
            full = E+star**2/mask.sum()
            total = y.sum()
            base = (u[a[mask]]*logs[mask]).sum()
            G = (u[a[mask]]*logs[mask]*u[b[mask]]*np.log(b[mask])/kappa).sum()
            assert abs(G-(base+total-d.sum()-star))<1e-6*n
            row.extend([E/n,full/n,abs(total)/n,star/n,G/n])
        assert row[5] == row[10]
        records.append(row)
    print(power,len(ns),qmod,flush=True)
    print("F ratios",min(ratios),np.median(ratios),max(ratios),flush=True)
    data = np.array(records)
    for name, arr in zip(('prime','half','avoid'),np.hsplit(data,3)):
        print(name,'E/n full/n |T|/n star/n G/n',flush=True)
        print(np.round(np.array([arr.min(0),np.median(arr,axis=0),arr.max(0)]),6),flush=True)
for exponent in (16,18,20,22):
    run(exponent)
