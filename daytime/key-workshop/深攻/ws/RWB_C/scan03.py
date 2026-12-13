# Import the two source programs in memory, read only. Run with python -B.
import os
for var in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','NUMBA_NUM_THREADS'):
    os.environ[var]='1'
import runpy, math
import numpy as np
from numba import njit
base='../../../白板4/ws/'
src=runpy.run_path(base+'WB4_03/probe.py')
import sys
sys.path.insert(0,base+'WB4_04')
import check
four=vars(check)
@njit
def levels(n,primes):
    big=np.ones(n+1,np.int32)
    rest=np.arange(n+1,dtype=np.int32)
    for p in primes:
        for j in range(p,n+1,p):
            big[j]=p
            rest[j]=j//p
            while rest[j]%p==0: rest[j]//=p
    return big,rest
@njit
def calc(big,rest,h,g):
    n=len(rest)-1
    f=np.zeros(n+1,np.complex128)
    b=np.ones(n+1,np.complex128)
    f[1]=1
    for i in range(2,n+1):
        f[i]=f[rest[i]]*h[big[i]]
        b[i]=b[rest[i]]*g[big[i]]
    f[1]=0
    return f,b
def prep(n):
    args=[]
    mu=four['sieve'](math.isqrt(n))[0]
    for i in range(1,len(mu)):
        for j in range(i,len(mu)//i+1):
            if i*j>=len(mu) or mu[i]*mu[j]==0:continue
            d=math.gcd(i,j)
            args.append((i,j,d,pow(i//d,-1,j//d),i*j//d,mu[i]*mu[j]*(1+(i!=j))))
    return np.array(args,dtype=np.int64)
@njit
def small(start,end,args):
    out=np.zeros(((end-start)//2,int(math.sqrt(end))+1))
    for k in range(len(args)):
        i,j,d,inv,z,sign=args[k]
        off=i+j+(i==1)+(j==1)
        m=i*j
        step=2*d if d%2 else d
        for x in range(((max(start,m*m)+step-1)//step)*step,end,step):
            r=((x-off)//d*inv)%(j//d)
            out[(x-start)//2,m]+=sign*((x-off-i*r)//z+1-(x-3)/z)
    return out
def rules(n=128):
    t,w=np.polynomial.legendre.leggauss(n)
    s=1/16+0.75j*t[n//2:]
    return s,w[n//2:],np.array([src['common'](z) for z in s])
def scan(n=1048576,lo=65536):
    s,w,bases=rules()
    pr=np.flatnonzero(four['sieve'](n)[1])
    big,rest=levels(n,pr)
    ids=np.arange(lo,n+1,2)
    arr=np.empty((len(s),len(ids)),complex)
    h=np.ones(n+1,complex)
    g=h.copy()
    u=np.log(pr)
    for k,z in enumerate(s):
        v=np.exp(-z*u)
        h[pr]=1-v
        g[pr]=1+v*v/(pr-2*v)
        f,b=calc(big,rest,h,g)
        if k==0: assert abs(bases[k]*b[n]-src['local'](n,z,bases[k]))<1.e-11
        # zero padding to avoid circular wrap even at the left endpoint
        tmp=np.fft.fft(f,2*n)
        arr[k]=np.fft.ifft(tmp*tmp)[ids]-(ids-3)*bases[k]*b[ids]
    args=prep(n)
    coeff=np.arange(math.isqrt(n+2)+1).clip(1)[:,None]**(-s)
    scores=[]
    for i in range(0,len(ids),2048):
        x=ids[i:i+2048]
        a=small(x[0],x[-1]+2,args)
        if i in (0,4096):
            test=src['low_coefficients'](int(x[-1]))
            assert np.max(abs(a[-1,1:len(test)+1]-test))<1e-9
        val=arr[:,i:i+len(x)].T-a@coeff[:a.shape[1]]
        scores.extend(np.sqrt(abs(val)**2@w)/x**.65)
    scores=np.array(scores)
    for m in [65536,131072,262144,524288,1048576]:
        j=np.flatnonzero((ids>=m)&(ids<2*m))
        j=j[np.argsort(-scores[j])[:5]]
        print('top03',m,list(zip(ids[j].tolist(),scores[j].tolist())),flush=True)
    for m in [65536,262144,524288,1001000,1048576]:
        print('check',m,scores[(m-lo)//2])
if __name__=='__main__':scan()
