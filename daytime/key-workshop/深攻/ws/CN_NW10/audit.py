"""NW10_c independent checks. Run with D:/anaconda/python.exe -B audit.py."""
import os
os.environ['OMP_NUM_THREADS'] = '1'
os.environ['OPENBLAS_NUM_THREADS'] = '1'
os.environ['MKL_NUM_THREADS'] = '1'
import math
import numpy as np
from numpy.polynomial import Chebyshev as Ch


def root(n, a, b):
    # floor(n**(a/b)), including exact powers
    r = int(n**(a/b))
    while r**b > n**a:
        r -= 1
    while (r+1)**b <= n**a:
        r += 1
    return r


def continuous():
    # For F=u*omega and H=u*omega_lambda integrate F',H' interval by interval.
    f, h = Ch([1.], domain=[1,2]), Ch([-1.], domain=[1,2])
    integral = 0.
    for j in range(2,10):
        def step(prev, sign):
            der = Ch.interpolate(lambda t: sign*prev(t-1)/(t-1), 36, domain=[j,j+1])
            return der.integ(lbnd=j,k=prev(j))
        a,b = step(f,1), step(h,-1)
        if j >= 3:
            integrand = Ch.interpolate(lambda t: (f(t-1)*b(t)-h(t-1)*a(t))/(t-1),
                                       48, domain=[j,j+1])
            integral += integrand.integ(lbnd=j)(j+1)
        f,h = a,b
        print('u, F,H,-FH,integral from 3:',j+1, f(j+1), h(j+1), -f(j+1)*h(j+1),integral)
        if j == 5:
            print('window share',integral/(1-math.log(2)**2))
    assert abs(integral - f(10)*h(10) - (1-math.log(2)**2)) < 1e-10


def sieve(N):
    least = np.arange(N+1,dtype=np.int32)
    for p in range(2,math.isqrt(N)+1):
        if least[p] == p:
            np.minimum(least[p*p::p],p,out=least[p*p::p])
    least[1] = N+1
    primes = np.nonzero(least == np.arange(N+1,dtype=np.int32))[0][1:]
    lam = np.ones(N+1,dtype=np.int8)
    mu = np.ones(min(N,500000)+1,dtype=np.int8)
    for p in primes.tolist():
        power = p
        while power <= N:
            lam[power::power] *= -1
            power *= p
        if p < len(mu):
            mu[p::p] *= -1
            mu[p*p::p*p] = 0
    return least,primes,lam,mu


def controls(n,P):
    # P on 1,...,n-1. Orient consecutive pairs alternately, alternate isolated primes.
    pair = P & P[::-1]
    idx = np.arange(1,n)
    a = idx[pair & (idx < n//2)]
    b = idx[P & ~pair]
    W = np.ones(n-1,dtype=np.int8)
    W[P] = 0
    W[a[::2]-1] = W[n-a[1::2]-1] = 2
    W[b[::2]-1] = 2
    assert not np.any(P & (W==2) & (W[::-1]==2) & P[::-1])
    V = np.ones(n-1,dtype=np.int8)
    V[pair] = 0
    coin = np.ones(n-1,dtype=np.int8)
    coin[P] = 2*np.random.default_rng(n).integers(0,2,P.sum(),dtype=np.int8)
    return W,V,coin


def flow(n):
    z = root(n,1,3)
    t = lam[1:n]
    edge = np.minimum(lpf[1:n],lpf[n-1:0:-1])
    cut = edge > z
    P = lpf[1:n] == np.arange(1,n,dtype=np.int32)
    A = (P & P[::-1] & cut).sum()
    C = ((t==1) & (t[::-1]==1) & cut)[1:-1].sum()
    start = t.sum()
    end = -t[cut].sum()
    assert end == A-C-2*int(cut[0] and t[-1]==1)
    D = E = small = win = 0
    profile = []
    for p in primes[primes<=z].tolist():
        k = np.arange(1,(n-1)//p+1,dtype=np.int32)
        if n%p:
            k = k[(lpf[k]>=p) & (lpf[n-p*k]>p)]
            v,w = -lam[k].sum(),lam[n-p*k].sum()
            profile.append((p,int(v),int(w),int(v+w)))
            D += v+w
            if p**6 >= n:
                win += v+w
        else:
            part = lam[k[(lpf[k]>=p) & (lpf[n//p-k]>=p)]].sum()
            E += part
            if p <= math.log(n)/10:
                small += part
    assert -start+D-E == end
    print('n,z,A,C,-Phi3,ratio,Phi1,D,E,X1,windowD,minD_win:',n,z,A,C,end,
          round(end/A,7),start,D,E,D-E+small,win,min((d,p) for p,v,w,d in profile if p**6>=n))
    if n == 200000:
        print('p,unshifted,shifted,D',profile)
    if n<=200000:
        U,V,coin = controls(n,P)
        for name,H in [('U',U*U[::-1]),('even',(1+t)*(1+t[::-1])),
                       ('reflect',1-t*t[::-1]),('V',V),('coin',coin*coin[::-1])]:
            g = t*H
            x = g[edge<=z].sum()
            for p in primes[primes<=math.log(n)/10]:
                if not n%p:
                    x -= g[edge==p].sum()
            print(name,'Phi1,-Phi3,X1',g.sum(),-g[cut].sum(),x)


def weight(n,a):
    R = root(n,a,100)
    LR = math.log(R)
    y = np.zeros(n)
    for d in np.flatnonzero(mu[1:R])+1:
        y[d::d] += mu[d]*math.log(R/d)
    return R,(y/LR)**2


def pigeon(n,a):
    R,nu = weight(n,a)
    seg = slice(R+1,n-R)
    v = nu[seg]
    k = np.arange(1,n)
    P = lpf[1:n] == k
    U,V,coin = controls(n,P)
    P0 = P[seg.start-1:seg.stop-1]
    t = lam[seg]
    G = (P0 & P0[::-1]).sum()
    c = v-P0
    I1 = (P0*v[::-1]).sum()
    I2 = (v*v[::-1]).sum()
    L = 2*I1-I2
    assert abs(L - G + (c*c[::-1]).sum())<1e-8
    even = (1+t)*v/2
    fake = 2*(even*v[::-1]).sum()-I2
    oddcomp = (t==-1)*c
    assert abs(fake + L + 2*(oddcomp*v[::-1]).sum()) < 1e-8
    refl = -((1-t*t[::-1])*c*c[::-1]).sum()
    u = U[R:n-R-1]*P0
    violations = ((v-u)*(v-u)[::-1]<-1e-13).sum()
    u0 = 2*P0*(~P0[::-1])
    Lu0 = 2*(u0*v[::-1]).sum()-I2
    print('n,a,R,G,L,%,even,refl,Uviol,U0double,odd-cost',n,a,R,G,
          *(round(float(x),4) for x in [L,100*L/G,fake,refl,violations,Lu0,-fake-L]))


def certificate():
    n = 200000
    R,v = weight(n,55)
    assert R == 823 and 88**3 >= R**2
    m = np.arange(R+1,n//2,dtype=np.int64)
    r = n-m
    both = (lam[m]==1)&(lam[r]==1)
    late = m[both & (np.minimum(lpf[m],lpf[r])>58)]
    early = m[both & (np.minimum(lpf[m],lpf[r])==3)]
    eligible = late[(lpf[late]>=88)&(lpf[n-late]>=88)&(late**3>=R**5)]
    assert (len(late),len(early),len(eligible)) == (371,8245,66)
    keep = eligible[:18]
    drop = late[~np.isin(late,keep)][:342]
    pool = early[:6840]
    W = np.ones(n,dtype=np.int64)
    W[keep] = W[n-keep] = 20
    W[drop] = W[n-drop] = 0
    W[pool],W[n-pool] = 0,2
    h = W[1:]*W[:0:-1]
    least = np.minimum(lpf[1:n],lpf[n-1:0:-1])
    P = lpf[1:n] == np.arange(1,n)
    assert np.all(h[P | P[::-1]] == 1) and W.sum()==n and h.sum()==n-1
    assert np.all(h[(least!=3)&(least<=58)]==1)
    assert (h*lam[1:n]).sum()==-293
    assert (h*lam[1:n])[least<=58].sum()==1799-2*6840
    assert -(h*lam[1:n])[least>58].sum()==-11588
    G = 2*((lpf[m]==m)&(lpf[r]==r)).sum()
    assert G==2796 and G*81 < 2*18*400*16
    s = slice(R,n-R-1)
    c = v[1:]-P
    T = (h*(2*P.astype(float)-v[1:])*v[:0:-1])[s].sum()
    assert abs(T-G+(h*c*c[::-1])[s].sum()) < 1e-8 and T < -3924/81
    print('certificate: kept m',keep)
    print('G, X1, L2, rational upper bound numerator /81:',G,1799-2*6840,
          G-(h*c*c[::-1])[s].sum(),G*81-2*18*400*16)


def window():
    for p in [5,7,11]:
        hi = min(1500000,p**6)
        lo = p**3+1 if p<11 else 1488000
        u = np.arange(1,hi//p+1)
        u = u[lpf[u]>=p]
        vals = []
        for n in range(lo,hi+1,2):
            if n%p == 0:
                continue
            k = u[u*p<n]
            k = k[lpf[n-p*k]>p]
            a,b = -lam[k].sum(),lam[n-p*k].sum()
            vals.append((int(a+b),n,int(a),int(b)))
        print('p, lo, hi, cases, negatives, (min,n,A,B)',p,lo,hi,len(vals),
              sum(d<0 for d,*_ in vals),min(vals))


if __name__ == '__main__':
    continuous()
    lpf,primes,lam,mu = sieve(10000000)
    for n in [20000,50000,100000,100006,120000,200000,1000000,8648640,9699690,10000000]:
        flow(n)
    for n in [100000,100006]:
        for a in [40,50,55,60,65,70,75,85]:
            pigeon(n,a)
    certificate()
    window()
    for n in [50000,200000,500000]:
        for a in [40,50,55,60,65,70,75,85,100]:
            R,v = weight(n,a)
            print('mass n,a,sumLR^2/nlogn,sumv^2/pi',n,a,
                  round(v.sum()*math.log(R)**2/(n*math.log(n)),7),
                  round((v*v).sum()/(primes<n).sum(),7))
