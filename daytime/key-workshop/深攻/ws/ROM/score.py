"""Finite P2OM coefficients, independent circle check and pure histogram controls."""
import os
for key in ('OMP','OPENBLAS','MKL','NUMBA','NUMEXPR'):
    os.environ[key+'_NUM_THREADS']='1'
import numpy as np
from math import log, ceil, comb, isqrt, gcd
import csv
from numpy.polynomial.polynomial import polyval, polymul, polysub, polyadd

def histograms():
    tabs={}
    with open('tables.csv') as f:
        for n,i,j,c in list(csv.reader(f))[1:]:
            tabs.setdefault(int(n),np.zeros((21,21),dtype=np.int64))[int(i),int(j)]=int(c)
    return tabs

def shift(poly,a,b):
    return np.array([sum(comb(j,i)*a**(j-i)*b**i*poly[j]
                         for j in range(i,len(poly))) for i in range(len(poly))])

def factors(n):
    k=2
    res=[]
    while k*k<=n:
        while not n%k:
            res.append(k)
            n//=k
        k+=1
    if n>1:res.append(n)
    return res

def crt_terms(n,T):
    # Return d,e, exact unweighted count, and integer coefficients b_d*b_e
    mob=[(1,1)]
    for p in sorted(set(factors(n))):
        mob.extend([(p*k,-s) for k,s in mob])
    b={}
    for d in range(9,min(T//9,n-2)+1,2):
        if gcd(n,d)>1:continue
        f=factors(d)
        k=len(set(f))
        if len(f)<2:continue
        v=np.array([(-1)**(k-j)*comb(k,j) for j in range(k+1)],dtype=np.int64)
        if k==len(f):
            v[1]+=v[0]
            b[d]=v[1:]
        else:b[d]=np.pad(v,(len(f)-k-1,0))
    for d,u in b.items():
        for e,v in b.items():
            if d*e>T:break
            if gcd(d,e)>1:continue
            # m=h*d*j, r=0 mod e. 1 and n-1 cannot occur.
            C=0
            for h,s in mob:
                a=n*pow(h*d,-1,e)%e
                C+=s*(((n-1)//(h*d)-a)//e+1)
            yield d,e,C,np.convolve(u,v)

def test_crt():
    for n in range(32,251,2):
        pol=np.zeros(20,dtype=np.int64)
        for d,e,C,prod in crt_terms(n,n*n):
            assert C==sum(1 for m in range(d,n,d) if gcd(m,n)==1 and (n-m)%e==0)
            pol[:len(prod)]+=C*prod
        exact=np.zeros_like(pol)
        for m in range(2,n-1):
            if gcd(m,n)==1:
                i,j=len(factors(m))-1,len(factors(n-m))-1
                exact[0]+=1
                exact[i+j]+=1
                exact[i]-=1
                exact[j]-=1
        assert np.array_equal(exact,pol)

def evaluate(n,H):
    L=log(n)
    M=int(H.sum())
    A=H.sum(axis=1)/M
    rho=A[0]
    J=ceil(log(35000*(1+L)**6)/log(4/3))
    K=np.array([1.])
    for p in range(3,98,2):
        if n%p and all(p%q for q in range(2,isqrt(p)+1)):
            K=polymul(K,[1-1/(p-1)**2,2/(p-1)**2,-1/(p-1)**2])
    kap=K[0]
    def diagonal(h):
        return np.bincount(np.indices(h.shape).sum(axis=0).ravel(),h.ravel())/M
    Z=diagonal(H)
    # Independent reconstruction with no entries on either axis.
    C=H.copy()
    C[0,:]=C[:,0]=0
    recovered=diagonal(C)
    recovered[:21]+=2*(A-C.sum(axis=1)/M)
    recovered[0]+=C.sum()/M-1
    assert max(abs(recovered-Z))<1e-14
    base=polymul(polymul(A,A),K)
    e=np.r_[1.,np.cumprod(log(rho)/np.arange(1,J+1))]/rho
    grid=.125*(1+np.exp(2j*np.pi*np.arange(512)/512))
    errs=[]
    def score(pol):
        d=2*np.convolve(shift(pol,.5,.5),e)[:J+1]/kap
        d[::2]=0
        v=shift(d,-.75,.25)
        def D(s): return rho**(2*(s-1))*polyval(s,pol)/kap
        ref=np.fft.fft(D(grid)-D(1-grid))/512
        errs.extend([abs(abs(ref).sum()-abs(v).sum()),max(abs(ref[:J+1]-v)),
                     abs(polyval(-1.,v)-D(0)+D(1))])
        return abs(v).sum()
    def X(z):return score(polysub(z,base))
    true=X(Z)
    endpoint=Z[0]/(kap*rho**2)-1
    # U assigns opposite weights to paired primes. Unpaired primes are
    # split as evenly as possible inside each layer (deterministic).
    U=Z.copy()
    U[:3]+=Z[0]*np.array([-1.,2.,-1.])
    for j in range(1,21):
        U[j:j+2]+=2*(H[0,j]%2)*np.array([1.,-1.])/M
    deleted=Z.copy()
    deleted[:3]+=Z[0]*np.array([-1.,0.,1.])
    # Same family of conditional first-moment preserving switches as OMS.
    v=np.zeros(21)
    v[1:4]=[1,-2,1]
    delta=np.outer(v,v)
    sel=delta!=0
    delta*=.5*min(H[sel]/abs(delta[sel]))
    assert max(abs(delta.sum(0)))==0 and max(abs(delta@np.arange(21)))==0
    change=diagonal(delta)
    xp,xm=X(Z+change),X(Z-change)
    correction=np.zeros(41)
    terms=0
    for d,f,C,prod in crt_terms(n,isqrt(isqrt(n))):
        terms+=1
        correction[:len(prod)]+=((M-d*f*C)/(M*d*f))*prod
    short=score(correction)
    approx=X(Z+correction)
    XU= X(U)
    XV= X(deleted)
    assert XU>.999 and XV>.999 and max(errs)<2e-11
    return dict(N=n,M=M,prime=int(H[0].sum()),PP=int(H[0,0]),J=J,kappa=kap,
                X=true,endpoint=endpoint,extra=true-abs(endpoint),LX=L*true,
                scaled=true/L**.125,U=XU,V=XV,plus=xp,minus=xm,terms=terms,
                short=short,approx=approx,check=max(errs))

if __name__=='__main__':
    test_crt()
    rows=[evaluate(n,h) for n,h in histograms().items()]
    with open('scores.csv','w',newline='') as f:
        out=csv.DictWriter(f,fieldnames=rows[0])
        out.writeheader()
        out.writerows(rows)
    for r in rows:
        print(r['N'],r['PP'],*(f"{r[k]:.7f}" for k in ('X','endpoint','extra','LX','scaled','U','V','plus','minus')))
    print(len(rows),max(r['check'] for r in rows))
