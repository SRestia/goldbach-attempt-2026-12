"""Cross-check with a second basis, independent quadrature and truncated Euler product."""
import scan as m
import numpy as np
import csv, math
from numpy.polynomial.polynomial import polyval
def read(filename):
    with open(filename+'.csv') as f:
        return [{k:float(v) if k!='mode' else v for k,v in row.items()} for row in csv.DictReader(f)]
def summary(rows):
    print(len(rows),*[sum(r[k]<1 for r in rows) for k in ['Ry','J','split','strong']])
    for k in ('Ry','J','split','strong'):
        r=max(rows,key=lambda row:row[k])
        print(k,int(r['n']),r[k])
def check(n):
    lo,v,Q=m.window(n)
    N=len(v)
    K=int(max(v))+1
    X=np.zeros((Q,Q))
    Z=np.zeros_like(X)
    B=np.zeros((Q,K))
    C=np.zeros_like(B)
    for i in range(Q):
        d=i+1
        start=(-lo)%d
        B[i]=np.bincount(v[start::d],minlength=K)
        C[i]=np.bincount(v[::-1][start::d],minlength=K)
        for j in range(i+1):
            e=j+1
            g=math.gcd(d,e)
            l=d*e//g
            X[i,j]=X[j,i]=(lo+N-1)//l-(lo-1)//l
            if n%g==0:
                offset=d*((n//g)*pow(d//g,-1,e//g)%(e//g))
                Z[i,j]=Z[j,i]=(lo+N-1-offset)//l-(lo-1-offset)//l
    f=np.zeros(2*K-1)
    for t in [1,-1]:
        g=(X+t*Z)/2
        b=(B+t*C)/2
        sol=np.linalg.pinv(g,hermitian=True,rcond=1.e-12)@b
        assert np.max(np.abs(g@sol-b))<1e-5
        f+=t*sum(np.convolve(u,a) for u,a in zip(sol,b))/N
    y=np.bincount(v+v[::-1],minlength=2*K-1)/N-f
    # Gauss-Legendre on theta/theta_max=1-u^2
    from scipy.special import roots_legendre
    u,w=roots_legendre(160)
    u=(u+1)/2
    a=m.x/np.tan((math.pi*m.h/2)*(1-u**2))
    s=(2/(a+np.sqrt(a*a-4)))**2
    z=(s+m.r)/2/(1+m.r*s)
    return math.log(n)**3*np.sqrt((u*w)@(polyval(z,y)**2))
def factor(n):
    p=2
    while p*p<=n:
        while n%p==0:
            yield p
            n//=p
        p+=1
    if n>1: yield n
def arithmetic(r):
    n=int(r['n'])
    primes=list(factor(n))
    s=2*prod*math.prod((p-1)/(p-2) for p in set(primes) if p>2)
    d,phi,_,_,_,R=m.tables(int(r['Q']))
    trunc=(R@(n%d==0))@((R[:,0]/phi)**2)
    return dict(n=n,factors='*'.join(map(str,primes)),Ry=r['Ry'],J=r['J'],split=r['split'],
                full_over_trunc=s/trunc,observed_over_trunc=r['pairs']/r['expected'],
                observed_over_full=r['pairs']/r['expected']*trunc/s)
if __name__=='__main__':
    D,S,M,C=map(read,['direct','screen','multiples','controls'])
    assert [int(r['n']) for r in M]==list(range(30030*334,10**8+1,30030))
    allrows={int(r['n']):r for r in D+S+M}
    A=[r for n,r in sorted(allrows.items()) if 10**7<=n<=10**8]
    for sub in (A,M,[r for r in A if r['n']%510510==0],[r for r in A if r['n']>=70000000],
                [r for r in D if r['n']%510510==0],list(allrows.values())):
        summary(sub)
    for k in ['Ry','Ra','split','J','strong']:
        print('relative',k,max(abs(r[k]/allrows[int(r['n'])][k]-1) for r in C if r['mode']=='real'))
    m.omega=m.sieve(53000000)
    p=np.flatnonzero(m.omega[3:1000001]==0)+3
    prod=math.exp(np.log1p(-1./(p-1)**2).sum())
    rows=[arithmetic(r) for r in A]
    with open('arithmetic.csv','w',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=rows[0])
        writer.writeheader()
        writer.writerows(rows)
    for n in (1000004,1000024,4084080,11741730,19399380,10750316,80077132,77597520,96996900,100000000):
        r=allrows[n]
        print(arithmetic(r),'check',check(n)/r['Ry']-1)
    for mode in ['real','plus','minus','iid','half','U']:
        sel=[r for r in C if r['mode']==mode]
        print(mode,len(sel),sum(r['split']<1 for r in sel),min(r['split'] for r in sel))
