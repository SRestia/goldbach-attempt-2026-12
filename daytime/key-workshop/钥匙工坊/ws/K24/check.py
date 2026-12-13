"""K24. Run with D:/anaconda/python.exe -B check.py in this directory."""
import os
for v in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ[v] = "1"
import time
import numpy as np
from scipy.fft import rfft, irfft

t0 = time.monotonic()
def show(*args):
    print(*args, flush=True)

X = 100_000_000
L, H = 30_000_000, 45_000_000   # m=n/2, inclusive
lo, hi = L-1_200_000, H+1_200_000
prime = np.ones(X//2, dtype=bool)   # i corresponds to 2i+1
prime[0] = False
for p in range(3, 10001, 2):
    if prime[p//2]:
        prime[p*p//2::p] = False
idx = np.flatnonzero(prime)
assert idx.size+1 == 5761455
logs = np.log(2*idx+1)
base = np.arange(lo, hi+1, dtype=np.float64) * (4*0.6601618158468696)
# Prime factors larger than sqrt(hi) are handled by the residual.
residual = np.arange(lo,hi+1,dtype=np.int32)
for p in 2*idx[:1000]+1:
    if p*p > hi:
        break
    base[-lo%p::p] *= (p-1)/(p-2)
    d = int(p)
    while d <= hi:
        residual[-lo%d::d] //= int(p)
        d *= int(p)
while True:
    even = (residual%2==0)
    if not even.any():
        break
    residual[even] //= 2
large = residual>1
base[large] *= 1+1/(residual[large]-2)
del residual, large, even

def normalized(keep=None):
    a = np.zeros(X)
    if keep is None:
        a[idx] = logs
    else:
        a[idx] = (2*logs)*keep[idx]
    f = rfft(a, workers=1, overwrite_x=True)
    del a
    f *= f
    c = irfft(f, workers=1, overwrite_x=True)
    show('fft elapsed',time.monotonic()-t0)
    return c[lo-1:hi]/base

def direct(m,keep=None):
    i = idx[idx < m]
    i = i[prime[m-1-i]]
    if keep is not None:
        i = i[keep[i]&keep[m-1-i]]
    total = (np.log(2*i+1)*np.log(2*(m-1-i)+1)).sum()
    return (4 if keep is not None else 1)*total/base[m-lo]

z = normalized()
def bottom(x):
    a = x[L-lo:H-lo+1]
    ii = np.argpartition(a, 255)[:256]
    return ii[np.argsort(a[ii])]+L

mins = bottom(z)
m = int(mins[0])
show('lowest n,z',list(zip((2*mins[:6]).tolist(),z[mins[:6]-lo].tolist())))
rng = np.random.default_rng(2401)
def matched(a):
    steps = rng.choice(np.r_[np.arange(-900,0),np.arange(1,901)],size=a.size)
    return a+105*steps
ctrl = matched(mins)
pp = np.r_[2,2*idx[idx<=499999]+1]
def stats(name,x,centers,cut):
    s = x[centers-lo]
    show(name,'count, center mean',len(s),s.mean())
    for a,b in [(1,1000),(1000,1000000),(1,1000000)]:
        h = pp[(pp>a)&(pp<=b)]
        dif = np.r_[-h,h]
        av, tail, low = [], [], []
        for j in centers:
            y = x[j-lo+dif]
            av.append(y.mean())
            tail.append((y<=cut).mean())
            low.append(y.min())
        show('p',a,b,'k',len(dif),'mean, tail, min, relative deficit',np.mean(av),np.mean(tail),min(low),(1-np.mean(av))/(1-s.mean()))

def threshold(x):
    sample = x[L-lo:H-lo+1]
    cut = np.quantile(sample,.01)
    show('population mean, sd, 1% threshold',sample.mean(),sample.std(),cut)
    return cut

cut = threshold(z)
stats('min',z,mins[:1],cut)
stats('bottom',z,mins,cut)
stats('matched',z,ctrl,cut)
coin = np.random.default_rng(2402).integers(2,size=len(prime),dtype=np.int8).astype(bool)
left = idx[idx<m//2]
left = left[prime[m-1-left]]
coin[m-1-left] = ~coin[left]
if m%2:
    coin[m//2]=False
keep = coin & prime
assert not (keep[:m]&keep[:m][::-1]).any()
show('shadow paired blocks, kept up to n',len(left),keep[:m].sum())
u = normalized(keep)
for j in [m,m-2,m+2,m+999983,int(mins[1]),int(mins[-1])]:
    for label,x,k in [('P',z,None),('U',u,keep)]:
        val = direct(j,k)
        show('direct',2*j,label,val,'fft err',x[j-lo]-val)
        assert abs(x[j-lo]-val)<1e-10
ucut = threshold(u)
stats('hole',u,mins[:1],ucut)
stats('shadow matched',u,ctrl,ucut)
umins = bottom(u)[1:]
stats('shadow bottom ex hole',u,umins,ucut)
stats('shadow control ex hole',u,matched(umins),ucut)
u[m-lo]=z[m-lo]
show('max abs difference outside hole over full padded window',np.abs(z-u).max())
show('seconds',time.monotonic()-t0)
