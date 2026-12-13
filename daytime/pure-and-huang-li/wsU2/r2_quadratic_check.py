"""Finite diagnostic for r2_quadratic.md. No disk outputs. Use -I -B."""
from pathlib import Path
import sys
from math import log
import numpy as np
from scipy.fft import rfft,irfft
sys.path.insert(0,str(Path(__file__).resolve().parent))
from r2_half_check import factors, squarefree


def triangular(P,g):
    """Return sums over q+n=2i, q<=n, both odd, i<len(P); P,g indexed by (x-1)//2."""
    length=P.size
    result=np.zeros(length)
    # The arrays are disjointly supported, so the diagonal can be dropped.
    assert not np.any(P*g)
    m=1
    while m<length:
        for start in range(0,length,max(2*m,2**18)):
            p=P[start:start+max(2*m,2**18)].reshape(-1,2*m)
            v=g[start:start+max(2*m,2**18)].reshape(-1,2*m)
            s=irfft(rfft(p[:,:m],n=2*m,axis=1)*rfft(v[:,m:],n=2*m,axis=1),axis=1)
            # (q-1)//2+(n-1)//2+1 = N//2
            lo=2*start+m+1
            if lo<length:
                full=min(s.shape[0],(length-lo)//(4*m))
                if full:
                    result[lo:lo+4*m*full].reshape(-1,4*m)[:,:2*m]+=s[:full,:]
                lo+=4*m*full
                if full<s.shape[0] and lo<length:
                    length2=min(2*m,length-lo)
                    result[lo:lo+length2]+=s[full,:length2]
        m*=2
    return result


def layer_arrays(limit,F):
    primes=np.flatnonzero(F==np.arange(len(F)))
    primes=primes[primes>=2]
    C2=float(np.prod(1-1./(primes[1:]-1)**2))
    S=np.full(limit//2,2*C2)
    for p in primes[1:]:
        if p>limit//2:
            break
        S[p::p]*=(p-1)/(p-2)
    P=np.zeros(limit//2)
    P[(primes[1:]-1)//2]=np.log(primes[1:])
    layers=np.zeros((2,limit))
    for st in range(2,limit,2**18):
        n=np.arange(st,min(st+2**18,limit))
        p=F[n]
        b=n//p
        q=F[b]
        ok=(p<q)
        pair=ok & (q==b)
        i=n[pair]
        layers[0,i]=4*np.log(p[pair].astype(float))*np.log(q[pair].astype(float))/np.log(i)
        c=b//q
        tri=ok & (q<c) & (F[c]==c)
        i=n[tri]
        a1,a2,a3=(np.log(x[tri].astype(float)) for x in [p,q,c])
        layers[1,i]=(8*a1*a2-2*np.maximum(0,a1+a2-a3)**2)/np.log(i)
    A=[]
    for g in layers:
        w=triangular(P,g[1::2])
        w[2:]+=log(2)*g[2:limit-2:2]
        w[1:]/=S[1:]*np.arange(1,limit//2)
        A.append(w)
    return S,np.array(A),C2


def direct(N,small,primes,C2):
    S=2*C2
    n=N
    while n>1:
        p=int(small[n])
        if p!=2:
            S*=(p-1)/(p-2)
        while n%p==0:
            n//=p
    B=np.zeros(12)
    counts=np.zeros(12,dtype=int)
    neg=pos=0
    for q in primes[:np.searchsorted(primes,N//2,side="right")]:
        q=int(q)
        n=N-q
        ps=squarefree(n,small)
        if ps is None:
            continue
        k=len(ps)
        D=[1]
        for p in ps:
            D+=[-p*d for d in D if (p*d)**2<n]
        V=sum((1 if d>0 else -1)*log(n/(d*d))**2 for d in D)/log(n)
        if k==1:
            assert abs(V-log(n))<1e-11
        if k>2 and k%2==0:
            assert abs(V)<1e-10
        if k==5:
            assert V<1e-10
        if k>=7 and k%2:
            neg+=V<-1e-10
            pos+=V>1e-10
        counts[k]+=1
        B[k]+=V*log(q)
    B/=(N*S/2)
    print("direct",N,"sum, prime, k=2,3,5,7+",
          np.round([B.sum(),B[1],B[2],B[3],B[5],B[7:].sum()],9),
          "counts",counts.tolist(),"hi signs",neg,pos,flush=True)
    return B


def main(e=22,top=24):
    small,primes=factors(1<<max(e,top))
    S,A,C2=layer_arrays(1<<e,small[:(1<<e)+1])
    print("tail product truncated at",1<<e,C2,flush=True)
    for j in range(14,e+1):
        l,r=1<<(j-2),1<<(j-1)
        lines=[]
        for v in [A[0],A[1],A[0]+A[1]]:
            i=l+int(np.argmax(v[l:r]))
            lines.append((round(float(np.mean(v[l:r])),7),round(float(v[i]),7),2*i))
        print(j,"rows",r-l,"(mean,max,N)",lines,flush=True)
    C2top=np.prod(1-1./(primes[1:]-1)**2)
    for N in sorted(set([10000,100000,1000000,2**20,(1<<e)-2,1<<top])):
        if N>len(small)-1:
            continue
        B=direct(N,small,primes,C2top)
        if N<1<<e:
            assert np.max(abs(A[:,N//2]*C2/C2top-B[2:4]))<1e-9


if __name__=="__main__":
    main(*map(int,sys.argv[1:]))
