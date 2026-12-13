"""Independent positive-z check of (5) at the two split failures. No T(0)."""
import os
for key in ['OMP_NUM_THREADS','MKL_NUM_THREADS','OPENBLAS_NUM_THREADS','NUMEXPR_NUM_THREADS']:
    os.environ[key]='1'
import math
import numpy as np
from check import factors,matrices

for n in [1000042,131072]:
    w=int(n/(2*math.log(n)))
    N=2*w+1
    lo=n//2-w
    hi=lo+N-1
    Q=int(N**(1/3))
    v=np.arange(lo,hi+1)
    D=(v[:,None]%np.arange(1,Q+1)==0).astype(float)
    V=np.column_stack((D,D[::-1]))
    e,b=np.linalg.eigh(V.T@V)
    basis=V@(b[:,e>1e-5]/np.sqrt(e[e>1e-5]))
    z=np.array([.063,.125,.28,.49])
    # Full divisor sieve. g(d)=(z-1)^omega(d) z^(Omega(d)-omega(d)).
    small=np.ones(hi+1,bool)
    a=np.zeros(hi+1,np.int16)
    c=np.zeros_like(a)
    for p in range(2,hi+1):
        if small[p]:
            small[p*p::p]=False
            a[p::p]+=1
            t=p*p
            while t<=hi:
                c[t::t]+=1
                t*=p
    g=(z-1)**a[:,None]*z**c[:,None]
    big=np.zeros((N,len(z)))
    for j in range(1,hi//(Q+1)+1):
        start=max(Q+1,(lo+j-1)//j)
        if start*j<=hi:
            big[start*j-lo::j]+=g[start:hi//j+1]
    assert np.max(abs(big+D@g[1:Q+1]-z**(a[lo:,None]+c[lo:,None])))<1e-11
    high=(big-basis@(basis.T@big))/z
    literal=(high*high[::-1]).mean(0)
    # Direct comparison against the compressed kernel, using the same four z.
    import check
    check.z=np.r_[z,0.,.5]
    saved=[]
    def keep(values):
        saved.append(values.copy())
        return (1.,1.)
    check.rms=keep
    next(check.run(n,*factors(lo,hi)))
    print(n, literal, np.max(abs(literal-saved[1])))
    assert np.max(abs(literal-saved[1]))<1e-11
