"""Signed G3 diagnostics on powers of two. Run with python -B check.py."""
import os
for key in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[key] = "1"
from math import log, exp, pi, sqrt, isqrt
import numpy as np
from scipy.special import expit
from scipy.interpolate import CubicSpline
import csv

a = log(2.)
S = 2 * .6601618158468696
alpha = pi/.75

def filter_kernel(eta, dt, length):
    # Continuous inversion approximated by periodic quadrature in t.
    t = np.fft.fftfreq(length)*length*dt
    active = abs(t) < log(600/eta)/alpha
    def base(s):
        b = np.exp(-s*a/2)*(np.sinh(s*a/64)/(s*a/64))**8
        return b*np.exp(-eta*np.cos(alpha*(s-.75)))
    s = .46 + 1j*t[active]
    b = base(s)
    f = np.expm1((s-1)*a)/(s-1)
    c = (f*b/s).sum().real/(f*b).sum().real
    grid = np.arange(-length//2,length//2)*(2*pi/length/dt)
    def table(sig):
        s = sig + 1j*t[active]
        p = np.zeros(length,complex)
        p[active] = base(s)*(1/s-c)
        vals = np.fft.fftshift(np.fft.ifft(p)).real*length*dt/(2*pi)
        return CubicSpline(grid,vals)
    low, high = table(.46), table(1.04)
    def kernel(v):
        out = np.empty_like(v)
        for test,sig,fun in ((v>=0,.46,low),(v<0,1.04,high)):
            out[test] = np.exp(sig*v[test])*fun(v[test])
        return out
    return c,kernel

def data(N,K):
    L = log(N)
    z = int(exp(.35*L**.8))
    M = S*N/(2*L)
    limit = (K+1)*N
    prime = np.ones(limit,bool)
    prime[:2] = False
    for p in range(2,isqrt(limit-1)+1):
        if prime[p]: prime[p*p::p] = False
    lam = np.zeros(limit)
    ps = np.flatnonzero(prime)
    lam[ps] = np.log(ps)
    for p in ps[ps<=isqrt(limit-1)]:
        q = int(p)**2
        while q<limit:
            lam[q] = log(p)
            q *= int(p)
    mu = np.ones(N,np.int8)
    rough = np.ones(N,bool)
    for p in ps[ps<N]:
        mu[p::p] *= -1
        if p*p<N: mu[p*p::p*p] = 0
        if p<=z: rough[p::p] = False
    r = np.arange(N//2+1,N,2)
    r = r[rough[r] & (mu[r]!=0)]
    m = N-r
    H = np.full(len(r),.5)
    for d in range(2,int(N**(7/16))+1):
        if not (rough[d] and mu[d]): continue
        good = (r%d==0)
        val = .5-log(d)/np.log(r[good])
        t = 16*val-1
        w = np.array(t>=1,dtype=float)
        mid = (t>0)&(t<1)
        w[mid] = expit(1/(1-t[mid])-1/t[mid])
        H[good] += mu[d]*val*w
    A = H*mu[r]
    src = prime[m]*lam[m]
    signed = -np.dot(src,A)/M
    absH = np.dot(src,abs(A))/M
    P = np.dot(src,prime[r])/M
    ordinary = np.dot(src,H)/M
    C = np.dot(src,prime[r]-(1-mu[r])*H)/M
    assert abs(signed+ordinary+C-P)<1e-11
    colors = []
    for seed in (N,N+1):
        rng = np.random.default_rng(seed)
        col = rng.choice(np.array([-1,1],np.int8),N)
        if seed==N:
            pair = r[prime[r] & prime[m]]
            col[pair] = -col[N-pair]
        ext = np.ones(N,np.int8)
        for p in ps[ps<N]:
            if col[p]<0: ext[p::p] *= -1
        twist = 1-(1+ext[r])*(1-mu[r])
        colors.append(-np.dot((1+col[m])*src,H*twist)/M)
    V = -np.dot(src*(~prime[r]),A)/M
    assert abs(V-signed+P/2)<1e-11
    info = dict(N=N,z=z,signed=signed,absH=absH,P=P,O=ordinary,C=C,
                U=colors[0],iid=colors[1],Li=-ordinary,V=V)
    return info,M,r,A,lam

def project(info,M,r,A,lam,K,eta,dt=.016,length=262144):
    N = info['N']
    c,J = filter_kernel(eta,dt,length)
    # Each residue in the quotient by +/-1 occurs once among r>N/2.
    def term(x):
        return lam[x]*J(np.log(N/x))
    same = term(r)
    refl = term(N-r)
    total = same+refl
    for k in range(1,K+1):
        total += term(k*N+r)+term((k+1)*N-r)
    signal = np.zeros(N//2)
    i = np.flatnonzero(lam)
    i = i[i%2==1]
    signal[:] = np.bincount((i%N)//2,weights=term(i),minlength=N//2)
    signal = signal[:N//4]+signal[::-1][:N//4]
    test = np.zeros(N//4)
    test[(N-r)//2] = A
    principal = test.sum()*signal.mean()/M
    assert abs(np.dot(test,signal)-np.dot(A,total))<1.e-9*M
    x = 1
    seq = np.empty(N//4,int)
    for j in range(len(seq)):
        seq[j] = min(x,N-x)//2
        x = 5*x%N
    assert len(np.unique(seq))==N//4
    F = np.fft.fft(test[seq])[1:]
    Z = np.fft.fft(signal[seq])[1:]
    mixed = -np.vdot(F,Z)/(N//4*M)
    check = -np.dot(A,total)/M + principal
    assert abs(check-mixed)<1e-10
    return dict(**info,K=K,eta=eta,c=c,same=-np.dot(A,same)/M,
                refl=-np.dot(A,refl)/M,aliases=-np.dot(A,total-refl-same)/M,
                principal=principal,mixed=mixed.real,fft_err=abs(check-mixed))

if __name__=='__main__':
    with open('checks.csv','w',encoding='utf-8',newline='') as f:
        wr = None
        for N in (2**16,2**18,2**20):
            K = 8
            inputs = data(N,K)
            for eta in (1e-30,1e-100):
                row = project(*inputs,K,eta)
                second = project(*inputs,K,eta,dt=.012,length=524288)
                row['quad_diff'] = max(abs(row[key]-second[key]) for key in
                                       ('same','refl','aliases','principal','mixed','c'))
                if wr is None:
                    wr = csv.DictWriter(f,fieldnames=row.keys())
                    wr.writeheader()
                wr.writerow(row)
                print(row)

