"""Run with D:/anaconda/python.exe -B wb5.py in WB5. No file output."""
import os
for name in ('OMP_NUM_THREADS', 'MKL_NUM_THREADS', 'OPENBLAS_NUM_THREADS'):
    os.environ[name] = '1'
import numpy as np
from mpmath import iv

iv.dps = 75


def sieve(n):
    prime = np.ones(n, dtype=bool)
    prime[:2] = False
    for a in range(2, int(n**.5)+1):
        if prime[a]:
            prime[a*a::a] = False
    ps = np.flatnonzero(prime)
    omega = np.zeros(n, dtype=np.int8)
    spf = np.zeros(n, dtype=np.int32)
    b = np.ones(n)
    c = np.ones(n, complex)
    x = .12*np.log(ps)/np.log(n)
    for p, real, comp in zip(ps[::-1], -np.expm1(-x[::-1]),
                             -np.expm1(-(.1+.7j)*x[::-1])):
        spf[p::p] = p
        omega[p::p] += 1
        b[p::p] *= real
        c[p::p] *= comp
    h = 2*np.prod(1-1./(ps[1:]-1)**2)
    return prime, ps, spf, omega, b, c, (n-3)*h*(.12/np.log(n))**2


def det(a):
    if len(a) == 1:
        return a[0][0]
    return sum((-1)**j*v*det([row[:j]+row[j+1:] for row in a[1:]])
               for j,v in enumerate(a[0]))


def ilog(n):
    # log(n) = k log(2) + log(n/2**k). Atanh series, 0 <= x <= 1/3.
    def series(x):
        y = iv.mpf(0)
        for i in reversed(range(90)):
            y = 1/iv.mpf(2*i+1) + x*x*y
        return 2*x*y + iv.mpf([0, '1e-84'])
    k = n.bit_length()-1
    return k*series(iv.mpf(1)/3) + series(iv.mpf(n-2**k)/(n+2**k))


def factor(x,y):
    # 1-exp(-x-i*y), |x+i*y| <= .12. 45th degree Taylor enclosure.
    a, b = iv.mpf(1), iv.mpf(0)
    for i in range(45,0,-1):
        a,b = 1+(-x*a+y*b)/i,(-x*b-y*a)/i
    err = iv.mpf(['-1e-85','1e-85'])
    return 1-a+err,-b+err


def cert(n, spf, selected):
    # Eight columns and seven fixed linear forms. Maximal minors in interval arithmetic.
    one = iv.mpf(1)
    t = iv.mpf('.12')/ilog(n)

    def node(j):
        p = int(spf[j])
        q = j//p
        assert p**8 > n**3 and p < q and spf[q] == q and p*q == j
        x,y = t*ilog(p),t*ilog(q)
        a,b = factor(x/10,7*x/10)
        c,d = factor(y/10,7*y/10)
        return factor(x,0)[0]*factor(y,0)[0],a*c-b*d,a*d+b*c

    cols, penalty = [], []
    for j in selected:
        b,c,s = node(j)
        d,e,f = node(n-j)
        cols.append([one,b,c,s,d,e,f])
        penalty.append(iv.mpf('.21')*b*d+c*e-s*f)
    rows = list(zip(*cols))
    cof = [(-1)**j*det([r[:j]+r[j+1:] for r in rows]) for j in range(8)]
    dot = lambda v: sum(a*b for a,b in zip(penalty,v))
    sign = 1 if dot(cof) > 0 else -1
    u = [sign*v/(2*sum(abs(x) for x in cof)) for v in cof]
    assert dot(u) > 0
    for r in rows:
        assert 0 in sum(a*b for a,b in zip(r,u))
    print("certificate m:",selected)
    print("cofactor dot raw",dot(cof))
    print("delta g, delta h (unordered, unnormalised)",dot(u),
          dot([2*v+v*v for v in u]))
    print("u approx", [float(v.mid) for v in u])


def run(j):
    n = 2**j
    prime,ps,spf,om,b,c,D = sieve(n)
    m = np.arange(2,n-1)
    r = n-m
    k = om[m]+om[r]
    pp = prime[m]&prime[r]
    f = -((c[m]*c[r]).real+.21*b[m]*b[r])/D
    assert f[k>=3].max()<0 and f[k==2].min()>0
    print("j, PP, D, G, powers, E3, E4, E5+",j,int(pp.sum()),D,
          f[pp].sum(),f[(k==2)&~pp].sum(),-f[k==3].sum(),-f[k==4].sum(),-f[k>=5].sum())
    rng = np.random.default_rng(n)
    bits = np.ones(n, dtype=np.int8)
    bits[ps] = 2*rng.integers(0,2,len(ps))
    right = ps[(ps>n//2)&prime[n-ps]]
    keep = bits.copy()
    keep[right] = 2-keep[n-right]
    keep[n//2] = 0 if prime[n//2] else 1
    assert not (keep[m[pp]]*keep[r[pp]]).any()
    for label,weight in [('true',1), ('V0',~pp), ('U',keep[m]*keep[r]),
                         ('half',bits[m]*bits[r])]:
        a = f*weight
        print(label,"E, F", -a[k>=3].sum(),a.sum())
    if j == 20:
        ok = (om==2)&(spf>n**.375)
        cand = m[ok[m]&ok[r]&(m<r)]
        selected = [int(i) for i in cand if all(i0//spf[i0]<n and
                    spf[i0//spf[i0]]==i0//spf[i0] for i0 in (i,n-i))][:8]
        cert(n,spf,selected)


if __name__ == '__main__':
    for j in (16,18,20,22):
        run(j)
