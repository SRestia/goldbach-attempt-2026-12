"""K21 finite test. Run with OMP_NUM_THREADS=1 and Python -B."""
from math import isqrt, fsum
import numpy as np
from collections import defaultdict

K = (20, 22, 24, 0)
stress = [430882,785726,1530098,2727566,4044322,6131714]
N = (1 << max(K)) + 62
small = np.zeros(N+1, dtype=np.int32)
for p in range(2, isqrt(N)+1):
    if not small[p]:
        a = small[p*p::p]
        a[a == 0] = p
small[:2] = -1
pr = np.flatnonzero(small == 0)
records = defaultdict(list)
for k in K:
    for j,n in enumerate(stress if not k else [(1 << k)+2*i for i in range(32)]):
        t = (n+3)//4
        # Only points in [n/4,3n/4]. A prime is labelled 0.
        v = small[t:n-t+1]
        r = isqrt(n)
        ps = pr[:np.searchsorted(pr, r, side="right")]
        cuts = [next(x for x in range(int(n**(1/u))-1, r+2) if x**u > n) for u in (5,4,3,2)]
        x = np.flatnonzero((v==0)|(v>=cuts[0]))
        x = x[x <= (len(v)-1)//2]
        b = v[-1-x]
        x = x[(b==0)|(b>=cuts[0])]
        a, b = v[x],v[-1-x]
        mid = x*2==len(v)-1
        assert np.all(a[mid] == b[mid])
        pp = (a==0)&(b==0)
        rng = np.random.default_rng(21000+100*k+j)
        coin = rng.integers(0,2,size=len(a),dtype=np.int8).astype(bool)
        c2 = rng.integers(0,2,size=len(a),dtype=np.int8).astype(bool)
        # U has one end of each distinct PP pair, no prime midpoint,
        # other primes are kept with probability 1/2. C = all composites.
        for name, live in [('P',np.ones(len(x),bool)),('cut',~pp),
                           ('U',~pp & (((a!=0)&(b!=0))|coin)),
                           ('iid',((a!=0)|coin)&((b!=0)|c2|mid))]:
            m0 = int(2*live.sum()-mid[live].sum())
            assert m0
            z = ps[ps>=cuts[0]]
            weights = np.maximum(3,np.log(n)/np.log(z))**2/z
            # Orient an edge towards the smaller label below the cube root.
            # Count both endpoints of a tie. Above it count both bad ends.
            def hits(h, other, mask):
                return h[mask & (h!=0) & ((other==0)|(other>=h)|(other>=cuts[2]))]
            labels0 = np.concatenate((hits(a,b,live),hits(b,a,live & ~mid)))
            d0 = np.bincount(labels0,minlength=r+1)[z]
            const = 4*sum(weights)/m0**2
            score = const*sum(d0**2/weights)
            off0 = const*sum(d0*(d0-1)/weights)
            load = 2*sum(d0)/m0
            # All terms are counted per ordered endpoint, including ties.
            tail = (a>=cuts[2])&(b>=cuts[2])
            tie = (a==b)&(a>0)&(a<cuts[2])
            def mass(c):
                return int(2*(c&live).sum()-(c&live&mid).sum())
            assert 2*sum(d0)==m0-mass(pp)+mass(tail)+mass(tie)
            if name=='P':
                ref = d0.copy()
                if not k: print('stress',n,score,off0,load, mass(tie)/m0)
            if name=='cut': assert (d0==ref).all()
            # Corrected convention: only the left endpoint gets an early tie.
            d1 = d0-np.bincount(a[tie&live&~mid],minlength=r+1)[z]
            fix = int((live&mid&tie).sum())
            assert 2*sum(d1)==m0-mass(pp)+mass(tail)+fix
            e1 = const*sum(d1**2/weights)
            off1 = const*sum(d1*(d1-1)/weights)
            load1 = 2*sum(d1)/m0
            if name in ('cut','U'): assert e1>=1-1e-10
            if name=='P' and not k: print('corrected',n,e1,off1)
            records[k,name,'corrected'].append((e1,off1,load1,n,m0))
            assert score+1e-10>=load**2
            if name in ('U','cut'): assert load>=1
            if name=='iid': assert np.any(live & pp)
            records[k,name,'global'].append((score,off0,load,n,m0))
            for i,(lo,hi) in enumerate(zip(cuts,cuts[1:])):
                m = int(2*live.sum()-mid[live].sum())
                assert m
                labels = np.concatenate((a[live],b[live & ~mid]))
                d = np.bincount(labels,minlength=r+1)
                z = ps[(ps>=lo)&(ps<hi)]
                w = fsum(1/int(p) for p in z)
                total, diag = int(z @ (d[z]**2)), int(z @ d[z])
                e = w*total/m**2
                off = w*(total-diag)/m**2
                loss = d[z].sum()/m
                assert e+1e-11 >= loss**2
                records[k,name,i].append((e,off,loss,n,m))
                live &= ((a==0)|(a>=hi))&((b==0)|(b>=hi))
                if not live.any():
                    assert e>=.25-1e-10
                    break
            if name in ('U','cut'):
                assert not live.any()
            if name=='P':
                assert live.any()
for key,rows in records.items():
    worst = max(rows)
    if type(key[-1])==str:
        print(key,'range %.7f-%.7f maxOff %.7f load %.7f-%.7f maxVariance %.7f nMax %d fail(.96) %d fail(1) %d' %
            (min(rows)[0],worst[0],max(v[1] for v in rows),min(v[2] for v in rows),max(v[2] for v in rows),max(v[0]-v[2]**2 for v in rows),worst[3],
             sum(v[0]>.96 for v in rows),sum(v[0]>=1 for v in rows)))
        continue
    print(key,len(rows),'E range %.7f-%.7f maxOff %.7f maxLoss %.7f nMaxE %d fail(.230) %d fail(.25) %d' %
          (min(rows)[0],worst[0],max(v[1] for v in rows),max(v[2] for v in rows),worst[3],
           sum(v[0]>.230 for v in rows),sum(v[0]>=.25 for v in rows)))
for l in (239,10079):
    H = {x*x%l for x in range(1,l)}
    sums = {(a+b)%l for a in H for b in H}
    print(l,len(H),len(sums),0 in sums,[p for p in (2,3,5,7) if p in H])
    assert 0 not in sums and len(sums)==l-1

# Product-density benchmark only. Integrate F(u)=u*omega(u) by steps.
m = 100000
f = np.ones(4*m+1)
grid = 1+np.arange(4*m+1)/m
for j in (1,2,3):
    a = f[(j-1)*m:j*m+1]/grid[(j-1)*m:j*m+1]
    f[j*m+1:(j+1)*m+1] = f[j*m]+np.cumsum((a[:-1]+a[1:])/(2*m))
u = grid[m:]
h = u/(u-1)*f[:3*m+1]*np.maximum(f[m:],f[2*m])
v = np.maximum(u,3)**2
W = np.trapezoid(v/u,u)
print('model F(5), W, load, score', f[-1],W,2*np.trapezoid(h/u,u)/f[-1]**2,
      4*W*np.trapezoid(h*h/(u*v),u)/f[-1]**4)
