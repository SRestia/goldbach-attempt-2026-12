"""Ordered off-diagonal sums. Run with D:/anaconda/python.exe -B check.py."""
import os
os.environ["OMP_NUM_THREADS"] = "1"
import csv
import math
import numpy as np

def sieve(n):
    p = np.ones(n+1, dtype=bool)
    p[:2] = False
    for i in range(2, math.isqrt(n)+1):
        if p[i]:
            p[i*i::i] = False
    ps = np.flatnonzero(p)
    lam = np.ones(n+1, dtype=np.int8)
    lam[0] = 0
    lam[ps] = -1
    sf = np.ones(n+1, dtype=bool)
    for i in ps:
        if 2*i > n:
            break
        lam[2*i::i] *= -1
        if i*i > n:
            continue
        sf[i*i::i*i] = False
        h = i*i
        while h <= n:
            lam[h::h] *= -1
            h *= i
    return p,ps,lam,sf

def dot_off(x,mask):
    a = x[mask].astype(np.int64)
    return int(a.sum()*x.sum() - a@a)

def trial(n,p,ps,lam,sf,reps=32):
    U = math.isqrt(n)//3
    z = math.exp(.35*math.log(n)**.8)
    rough = np.ones(n+1, dtype=bool)
    for i in ps[ps<=z]:
        rough[::i] = False
    gp = np.count_nonzero(p[1:n//2] & p[n-1:n//2:-1])
    rng = np.random.default_rng(20261212+n)
    # One fixed sign per r within each replicate, shared across rows and windows.
    signs = rng.integers(0,2,(n+1,reps),dtype=np.int8)*2-1
    keys = ['M','sfM','true','Vzero','pairKeep','lock','reflection']
    out = {mode:dict.fromkeys(keys,0) for mode in ['box','literal']}
    rnd = {mode:np.zeros(reps,dtype=np.int64) for mode in out}
    for u in range(U,2*U):
        v = np.arange(1,(n-1)//u+1)
        assert v[-1] <= n//U and u*(2*U-1)<n//2
        v = v[sf[v] & rough[n-u*v]]
        r = n-u*v
        ok = (v>=U)&(v<2*U)
        factor = lam[v]*sf[r]
        real = factor*lam[r]
        zero = real.copy()
        zero[p[r]&p[n-r]] = 0
        lock = factor*lam[n-r]
        keep = np.where(p[r]|p[n-r],real,lock)
        ref = real-lock
        assert np.array_equal(zero[ok],real[ok]) and np.array_equal(lock,lam[u]*sf[r])
        random = signs[r]*factor[:,None]
        for mode in out:
            take = ok if mode=='box' else np.ones(len(r),bool)
            left = ok[take]
            for name,x in zip(keys,[np.ones_like(real),sf[r],real,zero,keep,lock,ref]):
                val = dot_off(x[take],left)
                if u==U and n==1000000:
                    y = x[take].astype(np.int64)
                    assert val == ((y[:,None]*y[None,:])*left[:,None]*(~np.eye(len(y),dtype=bool))).sum()
                out[mode][name] += val
            rnd[mode] += random[ok].sum(axis=0)*random[take].sum(axis=0)-int(sf[r[ok]].sum())
    for mode,d in out.items():
        assert (mode!='box' or d['Vzero']==d['true']) and d['lock']==d['sfM']
        yield dict(N=n,U=U,z=z,prime_pairs=gp,mode=mode,**d,
                   ratio=abs(d['true'])/d['M'],randomRMS=np.sqrt(np.mean(rnd[mode].astype(float)**2))/d['M'],
                   randomAbsMean=np.mean(abs(rnd[mode]))/d['M'],keepRatio=d['pairKeep']/d['M'],
                   lockRatio=d['lock']/d['M'],refRatio=d['reflection']/d['M'],
                   **{'random%02d'%i:b for i,b in enumerate(rnd[mode])})

if __name__=='__main__':
    ns = [1000000,2000000,4000000,6000000,8000000,9999998,10000000]
    data = sieve(max(ns))
    p,ps,lam,sf = data
    for a in range(1,10001):
        b,k,s = a,0,True
        for i in ps:
            if i*i>b: break
            if b%i==0:
                b//=i
                k+=1
                while b%i==0:
                    b//=i
                    k+=1
                    s=False
        assert sf[a]==s and lam[a]==(-1)**(k+int(b>1))
    with open('stats.csv','w',newline='',encoding='utf-8') as f:
        writer = None
        for n in ns:
            for row in trial(n,*data):
                if writer is None:
                    writer = csv.DictWriter(f,fieldnames=row)
                    writer.writeheader()
                writer.writerow(row)
                print(*list(row.values())[:18],flush=True)
