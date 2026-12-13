"""Run with D:/anaconda/python.exe -B probe.py. No input files or random sampling."""
import os
for key in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[key] = '1'
import numpy as np
from scipy.fft import fft, ifft, rfft, irfft

W = .1 + .7j

def square(a):
    n = 2 * len(a)
    if np.iscomplexobj(a):
        f = fft(a, n)
        f *= f
        return ifft(f, overwrite_x=True)[:len(a)+1]
    f = rfft(a, n)
    f *= f
    return irfft(f, n, overwrite_x=True)[:len(a)+1]

def low_part(X, p, zt):
    Y = X**.375
    mu = np.ones(int(Y)+1)
    for q in p:
        if q > Y:
            break
        mu[q::q] *= -1
        mu[q*q::q*q] = 0
    b = np.zeros(X, dtype=type(zt))
    for d in range(1,len(mu)):
        if mu[d]:
            b[d::d] += mu[d]*(d**(-zt)-Y**(-zt))
    b[1] = 0
    return b

def run(j):
    X = 2**j
    t = .12/np.log(X)
    prime = np.ones(X, dtype=bool)
    prime[:2] = False
    for k in range(2, int(X**.5)+1):
        if prime[k]:
            prime[k*k::k] = False
    p = np.flatnonzero(prime)
    odd = p[1:].astype(float)
    h = np.prod(1-1/(odd-1)**2) * 2
    n = np.arange(X//2+2, X+1, 2)
    # Index H by N/2, including N=X.
    H = np.full(X//2+1, h)
    for q in p[1:]:
        if q > X//2:
            break
        H[q::q] *= (q-1)/(q-2)
    base = H[n//2] * ((n-3)*t*t)
    print('j, count', j, len(n), flush=True)
    val = {}
    samples = np.linspace(0, len(n)-1, 32, dtype=int)
    ue = np.zeros(len(samples))
    uh = np.zeros(len(samples))
    for z in (1., W):
        b = np.ones(X, dtype=type(z))
        b[:2] = 0
        fac = -np.expm1(-z*t*np.log(p))
        for q,v in zip(p,fac):
            b[q::q] *= v
        full = square(b)[n]/base
        only = square(b*prime)[n]/base
        low = low_part(X,p,z*t)
        ll = square(low)[n]/base
        hh = square(b-low)[n]/base
        lh = (full-ll-hh)/2
        hp = square((b-low)*prime)[n]/base
        print('touching low, high high (true / V0 / V2)',z, abs(ll+2*lh-z*z).max(),
              abs(hh).max(), abs(hh-hp).min(), abs(hh+hp).min())
        print('low low, low high, high high, sum of maxima',z,
              abs(ll-z*z).max(),abs(lh).max(),abs(hh).max(),
              abs(ll-z*z).max()+2*abs(lh).max()+abs(hh).max(), flush=True)
        rng = np.random.default_rng(j)
        for ii, idx in enumerate(samples):
            m = n[idx]
            a = b[:m].copy()
            pp = p[p<m]
            bits = rng.integers(2,size=len(pp))
            k = np.flatnonzero((pp*2>m)&prime[m-pp])
            bits[k] = 1-bits[np.searchsorted(pp,m-pp[k])]
            bits[pp*2==m]=0
            a[pp] *= 2*bits
            ue[ii]=max(ue[ii],abs(np.sum(a[2:m-1]*a[m-2:1:-1])/base[idx]-z*z))
            a = b[:m]-low[:m]
            a[pp] *= 2*bits
            uh[ii]=max(uh[ii],abs(np.sum(a[2:m-1]*a[m-2:1:-1])/base[idx]))
        for shift in (0,-1,1):
            val[shift,z] = full+shift*only
        for i in (0, len(n)//3, -1):
            m = n[i]
            for a,ref in ((b,full),(b*prime,only)):
                direct = np.dot(a[2:m-1],a[m-2:1:-1])/base[i]
                assert abs(direct-ref[i]) < 1e-9
    print('random U min, fail count', ue.min(),(ue>.15).sum(),'U HH min', uh.min())
    for shift in (0,-1,1):
        r, c = val[shift,1.], val[shift,W]
        error_r, error_c = abs(r-1), abs(c-W**2)
        err = np.maximum(error_r,error_c)
        score = -c.real-.21*r
        print('shift %2d | maxima real %.8f complex %.8f | worst N %d | min error %.8f | fail %d | score min %.8f max %.8f' %
              (shift,error_r.max(),error_c.max(),n[err.argmax()],err.min(),
               (err>.15).sum(),score.min(), score.max()),flush=True)

if __name__=='__main__':
    for j in (16,18,20,22,21):
        run(j)
