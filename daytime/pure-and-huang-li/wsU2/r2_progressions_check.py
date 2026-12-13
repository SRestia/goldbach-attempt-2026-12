"""Block upper-excess moments for b*p+p'=N, b>=2. No file output.
Run D:/anaconda/python.exe -B -I r2_progressions_check.py.
"""
import argparse
from math import gcd, log, isqrt
import numpy as np


def tables(X,Q):
    isp = np.ones(X+1,dtype=bool)
    isp[:2] = False
    for p in range(2,isqrt(X)+1):
        if isp[p]:
            isp[p*p::p] = False
    primes = np.flatnonzero(isp)
    logs = np.log(primes)
    P = np.zeros(X+1)
    P[primes] = logs
    # f[m] is the local factor at the odd prime divisors of m.
    f = np.ones(X//2+1)
    mu = np.ones(X//Q+1,dtype=np.int8)
    for p in primes[1:]:
        if p>X//2:
            break
        f[p::p] *= (p-1)/(p-2)
        if p <= X//Q:
            mu[p::p] *= -1
            mu[p*p::p*p] = 0
    ss = 2*np.prod(1-1./(primes[1:]-1)**2)*f[X//4+1:]
    return primes, P, f, mu, ss


def main_term(X,pp,lp,f,mu):
    # Main term divided by S(N). b=d*k is odd, d divides N.
    # For N=2*d*j, the inequality b*p<N is j>k*p/2.
    predicted = np.zeros(X//2+1)
    if pp.size==0:
        return predicted[X//4+1:]
    bmax = (X-1)//int(pp[0])
    for d in range(1,bmax+1,2):
        if mu[d]==0:
            continue
        inc = np.zeros(X//(2*d)+1)
        for k in range(3 if d==1 else 1,bmax//d+1,2):
            end = np.searchsorted(pp,(X-1)//(k*d),side="right")
            # Several p give distinct jumps for this fixed k.
            idx = (k*pp[:end]+1)//2
            # d odd, k*p odd. k*d*p < X may be < d from the next multiple.
            ok = np.searchsorted(idx,len(inc))
            inc[idx[:ok]] += f[k*d]*lp[:ok]
        predicted[::d] += int(mu[d])*inc.cumsum()
    return predicted[X//4+1:]


def main(X, triple=False):
    Q = isqrt(isqrt(X))
    L = log(X)
    primes,P,f,mu,ss = tables(X,Q)
    N = np.arange(X//2+2,X+1,2)
    Z = np.zeros(len(N))
    signed = np.zeros(len(N))
    phat = np.fft.rfft(P,2*X)
    G = np.fft.irfft(phat*phat)[N]
    K = ((X.bit_length()-2).bit_length() if triple else 1)
    M = 0
    while (Q**K << M)<(X//2)**K:
        M += 1
    exceed = np.zeros(len(N),dtype=np.int32)
    q,checks,blocks = Q,0.,0
    top = np.zeros(len(N))
    runnerup = np.zeros(len(N))
    while blocks < M:
        blocks += 1
        # exact integer endpoints of Q*2^(i/K)
        hi = round(Q*2**(blocks/K))
        while hi**K > Q**K<<blocks:
            hi -= 1
        while (hi+1)**K <= Q**K<<blocks:
            hi += 1
        pp = primes[(primes>q)&(primes<=hi)&(primes<X//2)]
        if len(pp):
            lp = P[pp]
            g = np.zeros(X+1)
            for b in range(2,(X-1)//int(pp[0])+1):
                end = np.searchsorted(pp,(X-1)//b,side="right")
                g[pp[:end]*b] += lp[:end]
            h = np.fft.rfft(g,2*X)
            h *= phat
            actual = np.fft.irfft(h)[N]
            del h,g
            expected = main_term(X,pp,lp,f,mu)
            for i in (0,len(N)//2,len(N)-1):
                n = int(N[i])
                a,e = 0.,0.
                for b in range(2,(n-1)//int(pp[0])+1):
                    end = np.searchsorted(pp,(n-1)//b,side="right")
                    a += np.dot(lp[:end],P[n-b*pp[:end]])
                    if gcd(b,n)==1:
                        e += f[b]*lp[:end].sum()
                checks = max(checks,abs(actual[i]-a)/n,abs(expected[i]-e)/n)
            score = (actual/ss-expected)/N
            Z += np.maximum(0,score)
            signed += score
            exceed += score > .75/M
            runnerup = np.maximum(runnerup,np.minimum(score,top))
            top = np.maximum(top,score)
        q = hi
    assert checks<1.e-9
    err = G/(N*ss)+signed-1
    m2 = np.sum(Z**2)
    m4 = np.sum(Z**4)
    m6 = np.sum(Z**6)
    print(f"{X} {Q} {blocks} {m2:.8g} {m4:.8g} {m6:.8g} {np.max(Z):.9f} "
          f"{N[np.argmax(Z)]} {np.max(signed):.8g} {np.min(err):.8g} "
          f"{np.max(err):.8g} {np.min(G/(N*ss)):.8g} {checks:.3g}",flush=True)
    if triple:
        z = exceed.astype(float)
        triples = np.sum(z*(z-1)*(z-2))/M**3
        print(f"triples X={X} K={K} M={M} n1={np.sum(z>=1)} n3={np.sum(z>=3)} "
              f"max={int(np.max(z))} mass={np.sum(z)/M:.8g} "
              f"L3T={L**3*triples:.8g} top2={np.max(top+runnerup):.8g} "
              f"beyond2={np.max(Z-top-runnerup):.8g}",flush=True)


if __name__=="__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--powers",type=int,nargs="+",default=[10,12,14,16,18])
    p.add_argument("--triple",action="store_true")
    args = p.parse_args()
    print("X Q blocks sum2 sum4 sum6 peak peak_N max_signed error_min error_max G_min check")
    for i in args.powers:
        main(1<<i,args.triple)
