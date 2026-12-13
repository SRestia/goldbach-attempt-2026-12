"""Integer counts on the part of an even additive line with both ends > sqrt(N)."""
import csv
import math
from pathlib import Path
import numpy as np


def least_factor_odd(limit):
    # Index i represents 2*i+1. 0 means prime except at 1 (never queried).
    v = np.zeros((limit+1)//2, dtype=np.uint16)
    D = math.isqrt(limit)
    p = [d for d in range(3,D+1,2) if all(d%k for k in range(3,math.isqrt(d)+1,2))]
    for d in reversed(p):
        v[d*d//2::d] = d
    return v


def counts(N, v):
    D = math.isqrt(N)
    # Ordered pairs. A reflected view supplies the least factors on the other end.
    first = (D+1)//2
    last = N//2-first
    samples = v[first:last]
    R = 0
    hpc = np.zeros(D+1, dtype=np.int64)
    hcc = np.zeros_like(hpc)
    for i in range(0,len(samples),262144):
        u = samples[i:i+262144]
        t = samples[::-1][i:i+262144]
        r = u==0
        R += int(np.count_nonzero(r & (t==0)))
        hpc += np.bincount(t[r & (t!=0)],minlength=D+1)
        hcc += np.bincount(np.minimum(u,t)[(~r) & (t!=0)],minlength=D+1)
    assert R+2*hpc.sum()+hcc.sum()==len(samples)
    return R, hpc.sum()-np.cumsum(hpc), hcc.sum()-np.cumsum(hcc)


def cube_root(N):
    z = round(N**(1/3))
    while z**3>N:
        z-=1
    while (z+1)**3<=N:
        z+=1
    return z


def direct(N,z):
    def kind(t):
        r = next((d for d in range(2,math.isqrt(t)+1) if t%d==0),0)
        return 0 if not r else (1 if r>z else 2)
    rows = [(kind(x),kind(N-x)) for x in range(math.isqrt(N)+1,N-math.isqrt(N))]
    return tuple(rows.count(pair) for pair in [(0,0),(0,1),(1,1)])


def run():
    ns = sorted({2**k+j for k in range(12,25) for j in [-2,0,2]}
                | {210 * 2**i for i in range(5,17)} | {8552,27908})
    v=least_factor_odd(max(ns))
    rows=[]
    for n in ns:
        r,c,l = counts(n,v)
        assert r>0
        if n<=32768:
            for z in {2,cube_root(n),math.isqrt(math.isqrt(n)),math.isqrt(n)}:
                assert direct(n,z)==(r,c[z],l[z])
        z4=math.isqrt(math.isqrt(n))
        z3=cube_root(n)
        stopc = int(np.flatnonzero(c<r)[0])
        stopl = int(np.flatnonzero(l<r)[0])
        rows.append([n,math.isqrt(n),r,stopc,stopl,z4,int(c[z4]),int(l[z4]),
                     z3,int(c[z3]),int(l[z3]),r-int(l[z3])])
    out=Path(__file__).with_name('jlgb_rough.csv')
    with out.open('w',newline='',encoding='utf-8') as fp:
        w=csv.writer(fp)
        w.writerow(['N','D','R','first_C_below_R','first_L_below_R','z4','C4','L4',
                    'z3','C3','L3','R_minus_L3'])
        w.writerows(rows)
    print('centres',len(rows),'positive at cube root',sum(r[-1]>0 for r in rows))
    print('quarter-power deletion possible',sum(min(r[6:8])>=r[2] for r in rows))
    print('min relative margin at cube root',min(rows,key=lambda r:r[-1]/r[2]))
    print('largest five rows',*rows[-5:],sep='\n')


if __name__=='__main__':
    run()
