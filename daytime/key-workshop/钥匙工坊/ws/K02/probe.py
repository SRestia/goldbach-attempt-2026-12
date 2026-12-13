"""Local real-shift check of the balanced, untwisted 2/2 ratio. No data files."""
import os
for var in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ[var] = "1"
import numpy as np
import mpmath as mp
from math import pi, log

mp.mp.dps = 40
u = 1/8
def sieve(n):
    a = np.ones(n, bool)
    a[:2] = False
    for i in range(2, int(n**0.5)+1):
        if a[i]:
            a[i*i::i] = False
    return a

flags = sieve(4_000_000)
pr = np.flatnonzero(flags)[1:]

def Z(a,b,s,cut):
    def z2(w):
        return complex(mp.zeta(w)*(1-mp.power(2,-w)))
    p = pr[pr<cut].astype(float)
    h,k,d = p**(-a-s),p**(-b-s),p**(-2*s)
    # A_p = 1 - (h-d)(k-d)/((1-h)(1-k))
    return (z2(a+b)*z2(2*s)/(z2(a+s)*z2(b+s)) *
            np.exp(np.log1p(-(h-d)*(k-d)/((1-h)*(1-k))).sum()))

def model(q,s,cut,shift):
    def X(a,e):
        return complex((q/pi)**(.5-a)*mp.gamma((1+e-a)/2)/mp.gamma((e+a)/2))
    a,b = s+shift,s-shift
    H = sum(X(a,e)*X(b,e) for e in (0,1))/2
    return Z(a,b,s,cut)+H*Z(1-b,1-a,s,cut)

def hurwitz(s,x):
    y = 12+x
    val = y**(1-s)/(s-1)+0.5*y**(-s)
    for j in range(12):
        val += (x+j)**(-s)
    f = s
    for j in range(1,8):
        val += float(mp.bernpoly(2*j,0)/mp.factorial(2*j))*f*y**(-s-2*j+1)
        f *= (s+2*j-1)*(s+2*j)
    return val

def experiment(q,shift):
    s = .5+1/log(q)
    g = np.empty(q//4,np.int64)
    a = 1
    for i in range(len(g)):
        g[i] = a
        a = (5*a)%q
    def transform(v):
        x,y = v[g//2],v[(q-g)//2]
        return np.concatenate([np.fft.fft(x+y)[1::2],np.fft.fft(x-y)[1::2]])
    def L(t):
        return transform(hurwitz(t,np.arange(1,q,2)/q))*q**(-t)
    den = L(s)
    ls,lt = L(s+shift),L(s-np.conj(shift))
    ratio = ls*lt.conj()/abs(den)**2
    assert len(ratio)==q//4
    pred = model(q,s,4_000_000,shift).real
    exact = ratio.mean().real
    p = pr[pr<q]
    flip = np.zeros(q,dtype=np.int8)
    left = p[(p<q//2)&flags[q-p]]
    vals = []
    for seed in range(7):
        rng = np.random.default_rng(seed)
        flip[p] = 2*rng.integers(2,size=p.size)-1
        flip[q-left] = -flip[left]
        assert np.all((flip[p]!=1)|(flip[q-p]!=1))
        # Replace Euler multiplicities 1 by 2 or 0 at odd p<q.
        vp,vm = np.zeros(q//2,complex),np.zeros(q//2,complex)
        pk = np.ones_like(p)
        for k in range(1,101):
            pk = (pk*p)%q
            w = flip[p]*p.astype(float)**(-k*s)/k
            np.add.at(vp,pk//2,w*np.expm1(-k*shift*np.log(p)))
            np.add.at(vm,pk//2,w*np.expm1(k*np.conj(shift)*np.log(p)))
            if np.max(abs(w))*3**(k*u)<1e-15:
                break
        shadow = (ratio*np.exp(transform(vp)+transform(vm).conj())).mean()
        vals.append(abs(shadow-pred))
    err = abs(exact-pred)
    print(q, shift, 'R M E minU medU maxU cutDiff imag',*(f'{x:.9g}' for x in
          (exact,pred,err,min(vals),np.median(vals),max(vals),
           abs(pred-model(q,s,1_000_000,shift)),abs(ratio.mean().imag))),flush=True)
    return err,np.median(vals)

if __name__ == '__main__':
    for shift in (u,1j*u):
        results = [experiment(2**j,shift) for j in (12,14,16,18,20)]
        print('screen', all(e<.03 and m>3*e for e,m in results[-2:]))
