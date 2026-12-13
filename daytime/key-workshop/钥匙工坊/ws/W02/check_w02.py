"""W02. Deterministic, one thread. No files produced."""
import os
for key in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[key] = "1"
import math
import numpy as np
from numpy.polynomial.polynomial import polyval

r = 1/8
x = (1-r)/math.sqrt(r)
h = 2*math.atan(x/2)/math.pi

def nodes(size):
    # Conditional Poisson measure on the slit. Midpoint quadrature.
    u = (np.arange(size)+.5)*(math.pi*h/2/size)
    y = x/np.tan(u)
    s = (2/(y+np.sqrt(y*y-4)))**2
    return .5*(s+r)/(1+r*s)

def factor_counts(lo, hi):
    rem = np.arange(lo,hi+1,dtype=np.int64)
    cnt = np.zeros(len(rem),np.int8)
    sieve = np.ones(math.isqrt(hi)+1,bool)
    for p in range(2,len(sieve)):
        if sieve[p]:
            sieve[p*p::p] = False
            d = p
            while d <= hi:
                rem[(-lo)%d::d] //= p
                cnt[(-lo)%d::d] += 1
                d *= p
    cnt += (rem>1)
    return cnt-1

def local_model(lo,k,n):
    N = len(k)
    Q = int(np.cbrt(N))
    while (Q+1)**3<=N: Q+=1
    while Q**3>N: Q-=1
    assert lo>Q
    phi = np.arange(Q+1)
    mu = np.ones(Q+1,dtype=np.int64)
    for p in range(2,Q+1):
        if phi[p]==p:
            phi[p::p] -= phi[p::p]//p
            mu[p::p] *= -1
            mu[p*p::p*p] = 0
    K = int(max(k.max(),1))+1
    a = np.zeros((Q+1,K),np.int64)
    c = np.zeros(Q+1,np.int64)
    for d in range(1,Q+1):
        count = np.bincount(k[(-lo)%d::d],minlength=K)
        v = d*mu[1:Q//d+1]
        a[d::d] += v[:,None]*count
        if n%d==0: c[d::d] += v
    assert np.all(a[1:,0]==mu[1:]*a[1,0])
    assert all(sum(mu[d] for d in range(1,q+1) if q%d==0)==0
               for q in range(2,Q+1))
    return a[1:]/(N*phi[1:,None]),c[1:]

def model_poly(a,c):
    return sum(v*np.convolve(row,row) for v,row in zip(c,a))

def projected(lo,k,n,Q,K):
    N = len(k)
    direct = np.zeros((Q,Q))
    cross = np.zeros_like(direct)
    B = np.zeros((Q,K))
    C = np.zeros_like(B)
    for d in range(1,Q+1):
        B[d-1] = np.bincount(k[(-lo)%d::d],minlength=K)
        C[d-1] = np.bincount(k[::-1][(-lo)%d::d],minlength=K)
        for e in range(1,d+1):
            g = math.gcd(d,e)
            period = d*e//g
            direct[d-1,e-1] = direct[e-1,d-1] = (N+period-1-((-lo)%period))//period
            if n%g==0:
                residue = d*((n//g)*pow(d//g,-1,e//g)%(e//g))
                cross[d-1,e-1] = cross[e-1,d-1] = (N+period-1-((residue-lo)%period))//period
    F = np.zeros(2*K-1)
    for sign in (1,-1):
        gram = (direct+sign*cross)/2
        b = (B+sign*C)/2
        eig,v = np.linalg.eigh(gram)
        assert eig.min() > -1e-6
        keep = eig>1e-6
        sol = v[:,keep]@((v[:,keep].T@b)/eig[keep,None])
        assert np.max(abs(gram@sol-b))<1e-5
        F += sign*sum(np.convolve(row,s) for row,s in zip(b,sol))/N
    return F

def run(n,k):
    N = len(k)
    lo = (n-N+1)//2
    a,c = local_model(lo,k,n)
    H = model_poly(a,c)
    i = k+k[::-1]
    T = np.bincount(i,minlength=len(H))/N
    base_m = polyval(.25,a[0])
    F = projected(lo,k,n,len(c),a.shape[1])
    # Paired primes: select exactly one endpoint. Singleton center excluded.
    prime = k==0
    idx = np.flatnonzero(prime)
    rng = np.random.default_rng(n)
    sel = np.zeros(N,bool)
    sel[idx] = rng.integers(2,size=len(idx),dtype=np.uint8)
    left = np.flatnonzero((i[:N//2]==0))
    sel[N-1-left] = ~sel[left]
    sel[N//2] = False
    assert not np.any(sel & sel[::-1])
    aU = a.copy()
    aU[:,0] *= (2*sel.sum()/len(idx))
    TU = T.copy()
    TU[0] = 0
    dc = 2*np.bincount(i[sel],minlength=len(H))-np.bincount(i[prime],minlength=len(H))
    TU[1:] += 2*dc[1:]/N
    ref = T*(1-(-1.)**np.arange(len(T)))
    shadow = T.copy()
    shadow[0] = 0
    def score(t,b,m):
        def estimate(size):
            D = polyval(nodes(size),t-b)
            return np.mean(D*D)**.5
        err = estimate(16384)
        coarse = estimate(4096)
        return [err**h*m**(1-h)/b[0], abs(coarse/err-1)]
    vals = [score(T,H,3*base_m),
            score(TU,model_poly(aU,c),3*(base_m-a[0,0]+2*aU[0,0])),
            score(ref,H,4*base_m),score(shadow,H,3*base_m)]
    def parts(size):
        def rms(p): return np.mean(polyval(nodes(size),p)**2)**.5
        low,high = rms(F-H),rms(T-F)
        return (low+high)**h*(3*base_m)**(1-h)/H[0],low/(low+high),(low+high)*math.log(n)**4
    split,frac,strong = parts(16384)
    return [n,N,len(c),int(round(N*T[0])),H[0]*N,*[s[0] for s in vals],
            max(max(s[1] for s in vals),abs(parts(4096)[0]/split-1)),
            T[0]/polyval(.5,T),split,frac,strong]

print("h",h)
print("n N Q count H0*N true U reflection shadow change share_at_half split low_fraction strong")
for e in [6,7,8]:
    start = 10**e
    width = start//2
    radius = math.floor(start/(2*math.log(start)))
    low = width-radius
    factors = factor_counts(low,width+radius+32)
    rows = []
    for j in range(16):
        n = start+2*j
        w = math.floor(n/(2*math.log(n)))
        first = n//2-w-low
        assert first>=0
        row = run(n,factors[first:first+2*w+1])
        rows.append(row)
        print(*[f"{z:.9g}" for z in row],flush=True)
    table = np.array(rows)[:,5:]
    print("passes",np.sum(table<1,axis=0))
    for func in [np.min,np.median,np.max]:
        print(func.__name__,func(table,axis=0),flush=True)
