"""SALV independent finite checks, run with python -I -B checks.py. No data files."""
import math
import numpy as np

NMAX = 5_000_000
idx = np.arange(NMAX+1, dtype=np.int32)
spf = idx.copy()
for p in range(2, math.isqrt(NMAX)+1):
    if spf[p] == p:
        s = spf[p*p::p]
        np.minimum(s,p,out=s)
prime = (idx>=2) & (spf==idx)
primes = idx[prime]
mu = np.zeros_like(idx,dtype=np.int8)
mu[1] = 1
om = np.zeros_like(mu)
for k in range(NMAX.bit_length()):
    x = idx[max(2,2**k):2**(k+1)]
    q = x//spf[x]
    om[x] = om[q]+1
    mu[x] = -mu[q]*(spf[q]!=spf[x])
w = np.log(np.maximum(idx,1))*prime
lam = w.copy()
for p in primes[primes**np.int64(2)<=NMAX]:
    a = int(p)**2
    while a<=NMAX:
        lam[a]=w[p]
        a*=int(p)

def params(n):
    L=math.log(n)
    p = primes[(primes>2)&(n%primes==0)].astype(float)
    M=.6601618158468696*n/L*np.prod((p-1)/(p-2))
    z0=int(math.exp(math.sqrt(L)))
    V=np.prod(1.-1./primes[primes<=z0])
    return M,z0,V

def rough(x,z):
    return (x==1)|(spf[x]>z)

def white():
    # Verify sign tests without assuming a binary asymptotic.
    vals=[]
    for n in range(100,5001,2):
        m=idx[2:n-1]
        r=n-m
        mask=(mu[m]*mu[r]!=0)
        a=np.bincount((om[m]+om[r])[mask],minlength=3)
        assert a[2]==(prime[m]&prime[r]).sum()
        k=np.arange(len(a))
        def S(t): return a@t**k
        t=.5/math.log(math.log(n))
        ratio=((a*(3-k+(-1.)**k))@t**k)/(2*t*t*a[2])
        improved=((a*(3.5-k+.5*(-1.)**k))@t**k)/(2*t*t*a[2])
        t1=.2*t
        finite=(S(t1)/t1**3-S(t)/t**3)/(1/t1-1/t)/a[2]
        assert ratio<=improved+1e-10 and max(improved,finite)<=1+1e-10
        vals.append((ratio,improved,finite))
    print('NW04 even n=100..5000 Q, improved Q, finite diff / actual, minima, maxima, failures',
          np.min(vals,0),np.max(vals,0),np.sum(np.array(vals)<=0,0))
    for n in [100000,500000,1000000]:
        m=idx[2:n-1]
        r=n-m
        mask=(mu[m]*mu[r]!=0)
        k=(om[m]+om[r])[mask]
        a=np.bincount(k)
        t=.5/math.log(math.log(n))
        print('NW04 n,G,Q and improved Q bound/G',n,a[2],np.sum((3-k+(-1.)**k)*t**k)/(2*t*t*a[2]),
              np.sum((3.5-k+.5*(-1.)**k)*t**k)/(2*t*t*a[2]))
    for n in range(6860,100000,2):
        x=idx[2:n-1]
        r=n-x
        mask=(spf[x]>19)&(spf[r]>19)&(mu[x]*mu[r]!=0)
        k=(om[x]+om[r])[mask]
        rad=1/math.log(int(math.log(n)/math.log(19)))
        if np.sum((-rad)**k)<=0 and np.any(k==2):
            print('NW01 negative true P(-r), n y radius coeffs value',n,19,rad,np.bincount(k),np.sum((-rad)**k))
            break
    n=256
    y=np.arange(n//2)
    residues=np.array([pow(5,int(j),n) for j in y[:n//4]])
    assert len(set(residues))==n//4
    for label,a in [('primes',w),('Lambda',lam)]:
        f=a[residues]
        g=a[n-residues]
        even,odd=[np.sum(abs(np.fft.fft(b))**2)/(n//2) for b in [f+g,f-g]]
        print('NW10 n=256',label,even,odd,even-odd,2*(f@g))
        assert np.isclose(even-odd,2*(f@g))
    n=12
    x=idx[1:n]
    D=(x[:,None]%x==0).astype(float)
    J=np.eye(n-1)[::-1]
    inv=np.linalg.inv(D)
    K=inv.T@J@inv
    ell=np.log(x)
    print('NW04 n=12 min eig K+2I',np.linalg.eigvalsh(K+2*np.eye(n-1))[0])
    print('NW04 n=12 R_Lambda, relaxed lower bounds at lambda=10,100,1000',
          lam[x]@J@lam[x],[float(ell@np.linalg.solve(np.eye(n-1)+K/t,K@ell)) for t in (10,100,1000)])

def main_poly():
    n=2000000
    M,z0,V=params(n)
    r=idx[n//2+1:n]
    r=r[(spf[r]>19)&(mu[r]!=0)]
    b=rough(n-r,z0)/V
    for name,a in [('true',w[n-r]),('HA2',b*(1+mu[r]*rough(r,z0))),('reflect',w[n-r]*(1+mu[r]))]:
        A=np.bincount(om[r],weights=a)/M
        print('T3N',name,'coeffs/M',A,'P(-1),P(.5),P(1),P(1.5),P(2),derivative at 1 /M',
              np.polynomial.polynomial.polyval([-1,.5,1,1.5,2],A),np.arange(len(A))@A)

def entropy():
    n=1000000
    M,z0,V=params(n)
    for z in [17,50]:
        for D in [60,200]:
            d=idx[D:2*D]
            b=idx[n//(4*D):n//D+1]
            d=d[(spf[d]>z)&(mu[d]!=0)]
            b=b[(spf[b]>z)&(mu[b]!=0)]
            r=d[:,None]*b
            mask=(r>n//2)&(r<n)&(mu[r]!=0)
            ref=rough(n-r,z0)*mask/V
            q=ref.sum(0)/ref.sum()
            print('T3N1 z D distinct mu(d) E_ref mu(b)',z,D,np.unique(mu[d]),q@mu[b])
            for name,a in [('true',w[n-r]*mask),('HA2',ref*(1+mu[r]*rough(r,z0)))]:
                p=a.sum(0)/a.sum()
                ok=q>0
                print(name,'dropped prob, E mu(b) all, chi2 on shared domain',
                      p[~ok].sum(),p@mu[b],np.sum((p[ok]/p[ok].sum()-q[ok])**2/q[ok]))

def dilation():
    n=200000
    z=13
    m=idx[1:n//2]
    B=.5*np.sum(lam[m]*mu[n-m]*rough(n-m,z))
    # F = Lambda * Lambda + Lambda log, where * denotes Dirichlet convolution
    F=lam*np.log(np.maximum(idx,1))
    for a in idx[(lam>0)&(idx<=math.isqrt(13*n//2))]:
        b=idx[a:13*n//(2*a)+1]
        b=b[lam[b]>0]
        F[a*b]+=lam[a]*lam[b]*(1+(a!=b).astype(int))
    for q in [3,7,11,13]:
        x=idx[1:q*n//2]
        r=q*n-x
        on=x%q==0
        diag=.5*np.sum(F[x[on]]*mu[r[on]]*rough(r[on]//q,z))
        off=.5*np.sum(F[x[~on]]*mu[r[~on]]*rough(r[~on],z))
        raw=-2*math.log(q)*B
        corr=-.5*math.log(q)**2*mu[n-1]*rough(n-1,z)
        mixed=0.
        a=q
        k=1
        while a<n//2:
            corr-=.5*(2*k-1)*math.log(q)**2*mu[n-a]*rough(n-a,z)
            v=idx[2:(n//2-1)//a+1]
            v=v[(lam[v]>0)&(v%q!=0)]
            mixed-=math.log(q)*np.sum(lam[v]*mu[n-a*v]*rough(n-a*v,z))
            a*=q
            k+=1
        assert np.isclose(diag,raw+corr+mixed)
        fixed=F[q*m]-(m%q==0)*F[m]-(m==1)*math.log(q)**2
        assert np.allclose(fixed,2*math.log(q)*lam[m],atol=1e-10)
        fixed_diag=.5*np.sum(fixed*mu[r[on]]*rough(r[on]//q,z))
        assert np.isclose(raw,fixed_diag)
        print('T3N2 q raw powers mixed diag off total corrected_diag',q,raw,corr,mixed,diag,off,diag+off,fixed_diag)

def boxes():
    for n,A,C,z in [(2000000,600,1200,19),(5000000,1000,2000,23)]:
        M,z0,V=params(n)
        a=idx[A:2*A]
        c=idx[C:2*C]
        a=a[(spf[a]>z)&(mu[a]!=0)]
        c=c[(spf[c]>z)&(mu[c]!=0)]
        r=a[:,None]*c
        r=np.where((n//2<r)&(r<n),r,0)
        ok=mu[r]!=0
        W=w[n-r]*ok
        S=rough(n-r,z)*ok
        S=S*(W.sum()/S.sum())
        b=rough(n-r,z0)*ok/V
        def stat(X):
            full=np.sum((X@X.T)**2)
            diag=np.sum((X**2).sum(0)**2)+np.sum((X**2).sum(1)**2)-np.sum(X**4)
            return np.array([full,full-diag])
        print('T3N3 n, coprime edges, mu(a) values, mu(c) values',n,ok.sum(),np.unique(mu[a]),np.unique(mu[c]))
        for name,X in [('sieve',W-S),('reflection',W*(1+mu[r])-S),('HA2-b',b*mu[r]*rough(r,z0))]:
            print(name,'full/full, off/off',stat(X)/stat(W))

white()
main_poly()
entropy()
dilation()
boxes()
