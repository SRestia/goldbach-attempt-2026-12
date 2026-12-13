"""Run with OMP_NUM_THREADS=1 and python -B. No cached compilation."""
import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
import math
import numpy as np
from numba import njit


@njit
def arithmetic(limit):
    mu = np.ones(limit+1, np.int8)
    prime = np.ones(limit+1, np.bool_)
    prime[:2] = False
    for p in range(2, limit+1):
        if prime[p]:
            for k in range(p, limit+1, p):
                mu[k] *= -1
                if k > p:
                    prime[k] = False
            for k in range(p*p, limit+1, p*p):
                mu[k] = 0
    return mu, prime


@njit
def calc(n, J, mu, prime, width):
    # 2^j <= d < 2^(j+1), including the completion
    X = 8*n
    h = np.zeros(9)
    for k in range(1,9):
        h[k] = h[k-1]+1.0/k
    a = np.zeros(X+1)
    band = np.zeros(X+1, np.int8)
    frac = np.zeros(X+1)
    F = np.zeros((n+1,J))
    L = np.zeros(n+1)
    j = 0
    for d in range(1,X+1):
        if d == 2**(j+1):
            j += 1
        if width:
            z = math.log2(d)/width
            band[d] = int(z)
            frac[d] = z-int(z)
        else:
            band[d] = j
        if d <= n and prime[d]:
            k = d
            while k <= n:
                L[k] = math.log(d)
                k *= d
        if not mu[d]:
            continue
        v = mu[d]*(math.log(n/d)+h[8]-1/16 if d<=n else h[X//d])
        a[d] = v/d
        for m in range(d,n+1,d):
            F[m,band[d]] += (1-frac[d])*v
            if width:
                F[m,band[d]+1] += frac[d]*v
    M = np.zeros((J,J))
    vec = np.zeros(J)
    for q in range(1,X+1):
        if not mu[q]:
            continue
        g = math.gcd(q,n)
        c = int(mu[q//g])
        t = g
        p = 2
        while p*p<=t:
            if t%p==0:
                c *= p-1
                t //= p
            p += 1
        if t>1:
            c *= t-1
        for d in range(q,X+1,q):
            vec[band[d]] += (1-frac[d])*a[d]
            if width:
                vec[band[d]+1] += frac[d]*a[d]
        for i in range(band[q],J):
            for j in range(band[q],J):
                M[i,j] += c*vec[i]*vec[j]
        for i in range(band[q],J):
            vec[i] = 0.0
    mask = np.ones(n+1)
    err = 0.
    for m in range(2,n-1):
        err = max(err,abs(F[m].sum()-L[m]))
        if prime[m] and prime[n-m]:
            mask[m] = 0.
    assert err < 1.e-9
    return F[2:n-1],M*(n-3),L[2:n-1],mask[2:n-1]


def oriented_control(n,F,M,L,prime):
    # Random pair-free subset, not certified for arithmetic progressions.
    rng = np.random.default_rng(n)
    v = np.ones(n+1)
    p = np.flatnonzero(prime[2:n-1])+2
    v[p] = 2*rng.integers(0,2,len(p))
    small = p[(p<n//2) & prime[n-p]]
    v[n-small] = 2-v[small]
    if prime[n//2]:
        v[n//2] = 0
    w = v[2:n-1]*v[2:n-1][::-1]
    total = (w*L) @ L[::-1]
    mid = n//2-2
    assert not np.any(w[prime[2:n-1]&prime[2:n-1][::-1]])
    change = w[mid:].copy()
    change[0] = np.sqrt(change[0])
    nz = np.flatnonzero((L[mid:]!=0)&(change!=1))
    delta = (change[nz]-1)*L[mid+nz]
    z = np.log2(nz+n//2)/2
    i = z.astype(int)
    F[mid+nz,i] += (1-(z-i))*delta
    F[mid+nz,i+1] += (z-i)*delta
    E = F.T @ np.ascontiguousarray(F[::-1]) - M
    assert abs(E.sum()+M.sum()-total)<1.e-6*n
    return F.shape[1]*np.linalg.norm(E-E.mean())/M.sum()


def run(n,width):
    mu, prime = arithmetic(8*n)
    J = (8*n).bit_length() if width==0 else ((8*n).bit_length()-1)//width+2
    F,M,L,w = calc(n,J,mu,prime,width)
    R = L @ L[::-1]
    R0 = (w*L) @ L[::-1]
    E = F.T @ np.ascontiguousarray(F[::-1]) - M
    E0 = F.T @ (w[:,None]*F[::-1]) - M
    T = M.sum()
    assert abs(E.sum()+T-R)<1.e-6*n and abs(E0.sum()+T-R0)<1.e-6*n
    if n<=200:
        v = sum((math.log(n/d)+sum(1/i for i in range(1,9))-1/16 if d<=n
                 else sum(1/i for i in range(1,8*n//d+1)))*int(mu[d])/d
                *sum((math.log(n/e)+sum(1/i for i in range(1,9))-1/16 if e<=n
                 else sum(1/i for i in range(1,8*n//e+1)))*int(mu[e])/e*math.gcd(d,e)
                 for e in range(1,8*n+1) if n%math.gcd(d,e)==0) for d in range(1,8*n+1))
        assert abs(v-T/(n-3))<1.e-9
    i,j = np.unravel_index(np.abs(E).argmax(),E.shape)
    sim = oriented_control(n,F,M,L,prime) if width==2 else float('nan')
    print(n,width,*(f"{x:.6f}" for x in [T/n,R/n,np.abs(E).sum()/T,
          np.abs(E0).sum()/T, R0/n, np.max(np.abs(E))/T,
          J*np.linalg.norm(E)/T,J*np.linalg.norm(E0)/T,
          J*np.linalg.norm(E-E.mean())/T,
          J*np.linalg.norm(E0-E0.mean())/T,sim]),i,j,flush=True)


if __name__ == "__main__":
    print("n width T/n R/n L1/T erased_L1/T erased_R/n max/T F erased_F Z erased_Z simulated_Z i j")
    for n in [100,10000,30030,65536,99998,100000,240240,262144,524288,999998,1000000,1021020]:
        for width in [0,2]:
            run(n,width)
    for n in [1048576,1500002,1800000,2097152,2222222,2702700,3000000,3063060]:
        run(n,2)
