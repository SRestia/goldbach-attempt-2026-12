"""Independent check using a smallest-prime-factor sieve at the indicated extrema."""
import os
os.environ['OMP_NUM_THREADS']='1'
from math import log, isqrt
import numpy as np
from pathlib import Path
from scipy.integrate import quad

def verify():
    rows=Path('scan.txt').read_text(encoding='utf-8-sig').splitlines()
    targets=set()
    for row in rows:
        if row.startswith('block'):
            parts=row.split()
            targets.add(int(parts[3]))
            if parts[-1]!='-': targets.add(int(parts[-1]))
    nmax=max(targets)
    sp=np.arange(nmax+1,dtype=np.int32)
    for p in range(isqrt(nmax),1,-1):
        sp[p*p::p]=p
    for n in sorted(targets):
        h=int(n**.875)
        assert h**8<=n**7<(h+1)**8
        m=np.arange(h+1,n-h,2,dtype=np.int32)
        if m[0]%2==0: m=m+1
        if m[-1]+m[0]>n: m=m[:-1]
        assert m[0]+m[-1]==n
        prime=sp[m]==m
        w=np.zeros(len(m),np.int8)
        v=w.copy()
        j=w.copy()
        for a in np.unique(sp[m][sp[m]**1.0<=n**(1/3)+1]):
            if int(a)**8<n: continue
            idx=np.flatnonzero(sp[m]==a)
            rem=m[idx].copy()
            om=np.zeros(len(idx),np.int8)
            k=om.copy()
            while np.any(rem>1):
                d=sp[rem]
                om+=rem>1
                k+=(rem>1)&(d.astype(np.int64).clip(max=1000)**3<n)
                rem//=d
            w[idx]=(2-k)*(-1)**(om%2)
            if int(a)**6>=n: v[idx]=(-1)**(om%2)
            j[idx]=(om==3)&(k==1)
        tail=sp[m]>n**(1/3)+1
        v[tail]=np.where(prime[tail],-1,1)
        w[tail]=2*v[tail]
        X2=int(w[::-1][prime].sum())
        Y=int((j*v[::-1]).sum())
        line=next(s for s in rows if s.startswith('N ') and int(s.split()[14])==n)
        assert [X2,Y]==list(map(int,line.split()[17:19]))
        print(n,X2,Y,'ok')

if __name__=='__main__':
    verify()
    for a,b in [(1/8,1/3),(.2,.32)]:
        integral=quad(lambda t:log(2-3*t)/(t*(1-t)),a,b)[0]
        print(a,b,integral,integral*log(2))
    def density(t):
        return log(2-3*t)/(t*(1-t))
    low=sum(density(.2+j/10000) for j in range(1,1201))
    high=low+density(.2)-density(.32)
    print('matched .92 window bounds',*[.92*log(2)*x/10000 for x in (low,high)])
    block=[s.split() for s in Path('scan.txt').read_text(encoding='utf-8-sig').splitlines()
           if s.startswith('block ')]
    print('total, exceedances',sum(int(s[2]) for s in block),sum(int(s[5]) for s in block))
    samples=[s.split() for s in Path('scan.txt').read_text(encoding='utf-8-sig').splitlines()
             if s.startswith('N ')][-24:]
    print('K13 maximum (F/B,N), swapped exceedances',
          max((float(s[-2]),int(s[14])) for s in samples),sum(float(s[-1])>.05 for s in samples))

