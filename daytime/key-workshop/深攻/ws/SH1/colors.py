"""Generate prime weights. Run in SH1 with python -B colors.py, then python -B audit.py."""
import os
for k in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","NUMBA_NUM_THREADS"): os.environ[k]="1"
import numpy as np
import math,json
from numba import njit
N=2**24
def primes():
    s=np.ones(2*N+1,bool)
    s[:2]=False
    for p in range(2,math.isqrt(2*N)+1):
        if s[p]: s[p*p::p]=False
    return s

@njit
def balance(ps,paired,tie,limit,power):
    # two streams: matched lower primes and free primes; matched upper reflected
    h=np.zeros((2,limit+1,limit+1),np.int32)
    z=np.zeros(2*N+1,np.int8)
    for i in range(len(ps)):
        p=ps[i]
        if z[p]: continue
        k=int(paired[i])
        s=0
        for q in range(1,limit+1):
            v=h[k,q,(p//2)%q]
            s+=v**3 if power==3 else v
        a=tie[i] if s==0 else (1 if s<0 else -1)
        z[p]=a
        if k: z[N-p]=-a
        for q in range(1,limit+1): h[k,q,(p//2)%q]+=a
    return z[ps]

@njit
def scan(t,signs,start,end,best):
    # Each record = max range, half-modulus, residue in half coordinates, min, max
    for q in range(start,end):
        if (N+q-1)//q<=min(best[0,0],best[1,0]): return q
        states=np.zeros((q,2,3),np.int32)
        inv=(1<<32)//q
        for i in range(len(t)):
            j=t[i]
            a=j-q*((j*inv)>>32)
            if a>=q:a-=q
            for k in range(2):
                v=states[a,k,0]+signs[i,k]
                states[a,k,0]=v
                states[a,k,1]=min(states[a,k,1],v)
                states[a,k,2]=max(states[a,k,2],v)
        for a in range(q):
            for k in range(2):
                l,h=states[a,k,1],states[a,k,2]
                if h-l>best[k,0]:
                    best[k,0]=h-l
                    best[k,1]=q
                    best[k,2]=a
                    best[k,3]=l
                    best[k,4]=h
    return end

def star(s,ps,rng):
    # DY0 star, x=10N/11, k=3*l. Keep stars off target pairs.
    chi=np.zeros(len(s),np.int8) # twice coefficient
    edges=[]
    ks=[3*l for l in range(5,44) if s[l]]
    for k in ks:
        q=ps[(22*k*ps>13*N)&(11*k*ps<7*N)]
        p=N-k*q
        ok=s[p]&~s[N-q]
        for a,b in zip(p[ok].tolist(),q[ok].tolist()):
            assert 11*a>4*N and 22*a<9*N and b>max(ks) and not s[N-a]
            if not chi[b]: chi[b]=rng.choice([-1,1])
            assert not chi[a]
            chi[a]=chi[b]
            edges.append((a,k,b))
    print("stars",len(edges),len(set(b for a,k,b in edges)),flush=True)
    return chi[ps],np.array(edges,np.int32)
def main():
    assert __debug__
    s=primes()
    ps=np.flatnonzero(s)
    ix=ps[ps<N//2]
    ix=ix[s[N-ix]]
    assert len(ix)==45746
    paired=np.zeros(len(ps),np.int8)
    paired[np.searchsorted(ps,ix)]=1
    rng=np.random.default_rng(241264)
    signs=[]
    for limit,power in [(256,3),(96,1)]:
        t=rng.integers(2,size=len(ps),dtype=np.int8)*2-1
        a=balance(ps,paired,t,limit,power)
        assert (abs(a)==1).all() and (a[np.searchsorted(ps,ix)]+a[np.searchsorted(ps,N-ix)]==0).all()
        signs.append(a)
    z,edges=star(s,ps,rng)
    np.savez_compressed('colors.npz',prime=ps.astype(np.int32),MC=signs[0],U=signs[1],Star2=z,edges=edges,Half=rng.integers(2,size=len(ps),dtype=np.int8)*2-1)
    # All odd primes: q' test reduces to q'/2 for even q', q' for odd q'. 2 contributes at most 1.
    best=np.zeros((2,5),np.int64)
    t=(ps[1:]//2).astype(np.int32)
    both=np.stack(signs,axis=1)[1:].copy()
    records=[]
    for lo in range(1,N+1,2048):
        hi=scan(t,both,lo,lo+2048,best)
        print(hi,best.tolist(),flush=True)
        records.append([hi,best.tolist()])
        if hi<lo+2048:break
    for i,(v,q,a,l,h) in enumerate(best):
        c=both[t%q==a,i].cumsum()
        assert min(0,c.min())==l and max(0,c.max())==h and v>=((N+hi-1)//hi)
    with open('ap.json','w') as f:json.dump(dict(records=records,upper_including_2=(best[:,0]+1).tolist()),f,indent=1)
if __name__=='__main__':main()

