"""Independent numerical audit. Run D:/anaconda/python.exe -B audit.py."""
import os
os.environ["OMP_NUM_THREADS"] = "1"
import math
import numpy as np

C2 = 0.6601618158468696
TRUNC = 0.6601682965055038 / C2

def sieve(n):
    x = np.arange(n+1)
    mu, li, sp, tot, ss, vm = np.ones(n+1, int), np.ones(n+1, int), x.copy(), x.copy(), np.full(n+1, 2*C2), np.zeros(n+1)
    ss[1::2] = 0
    for p in range(2,n+1):
        if sp[p] != p:
            continue
        sp[p::p] = p
        tot[p::p] -= tot[p::p]//p
        mu[p::p] *= -1
        mu[p*p::p*p] = 0
        if p>2:
            ss[p::p] *= (p-1)/(p-2)
        v = p
        while v<=n:
            vm[v] = math.log(p)
            li[v::v] *= -1
            v *= p
    return mu, li, sp, tot, ss, vm

def second(n):
    mu, li, sp, _, ss, vm = sieve(n)
    D = n**(2/3)
    mt = 2*n*ss[n]
    divs = [[] for _ in range(n+1)]
    for d in range(1,n):
        if mu[d]:
            for m in range(d,n,d):
                divs[m].append(d)
    bands = np.zeros((5,2))
    r, raw, cells = np.zeros(2), 0., {}
    for m in range(2,n-1):
        if math.gcd(m,n)>1:
            continue
        v = n-m
        wt = np.array([1,1-li[m]*li[v]])
        r += wt*(2*vm[m]*vm[v]/mt)
        check = 0.
        for a in divs[m]:
            for b in divs[v]:
                d = a*b
                sign = int(mu[a]*mu[b])
                value = sign*math.log(d/D)**2
                check += value
                j = int(d**3>n*n)+int(d>n)+int(d**20>n**23)+int(d**5>n**8)
                bands[j] += wt*(value/mt)
                if not j:
                    raw += sign*math.log(m*v/d)**2/mt
                key = (m//a,v//b)
                if key[0]*key[1]<=400 and j:
                    cells[key] = cells.get(key,0.)+value/mt
        assert abs(check - 2*vm[m]*vm[v])<1.e-9
    assert max(abs(bands.sum(axis=0)-r))<1.e-10
    print("K2",n,"D",D,"pair",r,"low / high",bands[0],bands[1:].sum(axis=0))
    print("bands",bands[1:].T,"raw_low",raw)
    s, t = math.fsum(cells.values()), math.fsum(map(abs,cells.values()))
    print("k<=400",s,t,t/abs(s))

def bump(u,p=4.):
    return np.exp(-p/np.maximum(1-u*u,1e-15))

def first(n,theta,shadows=True):
    mu, li, sp, tot, ss, vm = sieve(2*n)
    x = np.arange(n+1)
    f = bump((x/n-.5)/.4)
    f *= n/f.sum()
    mt = ss[n]*(f@f)
    src = vm[:n+1]*f
    arr = [src]
    if shadows:
        rng = np.random.default_rng(n)
        primes = (sp[:n+1]==x)&(x>=2)
        support = vm[:n+1]>0
        pp = support & support[::-1]
        z = np.zeros(n+1,int)
        for group in (pp & (x<n//2),support & ~pp):
            idx = np.flatnonzero(group)
            for u in np.unique(idx%210):
                a = rng.permutation(idx[idx%210==u])
                z[a] = (np.arange(len(a))+rng.integers(2))%2*2
        z[pp & (x>n//2)] = (2-z[::-1])[pp & (x>n//2)]
        z[n//2]=0
        arr += [src*np.where(pp,1,z), src*z*primes, src*np.where(pp,z,1),
                src*(1+li[:n+1][::-1]), src*(1-li[:n+1]*li[:n+1][::-1]),
                (1+li[:n+1])*f, src*rng.integers(2,size=n+1)*2,src*z]
    def conv(a):
        return np.fft.irfft(np.fft.rfft(a,2*n+1)**2,2*n+1)
    hl = ss*conv(f)
    real = np.array([conv(a) for a in arr])
    r = np.array([a@a[::-1] for a in arr])
    q = int(n**theta+1.e-9)
    ds = np.arange(q//2+1,q)
    ws = np.array([bump(4*ds/q-3)])
    ws /= ws.sum(axis=1,keepdims=True)
    rows = []
    for d in ds:
        y = np.arange(d)
        rev = (n-y)%d
        ok = np.gcd(y,d)==1
        mask = ok & ok[rev]
        psi = np.array([np.bincount(x%d,a,minlength=d) for a in arr])
        e = (psi-n/tot[d])*mask
        plus = ((e+e[:,rev])**2).sum(axis=1)/4
        minus = ((e-e[:,rev])**2).sum(axis=1)/4
        i1 = (psi*psi[:,rev]).sum(axis=1)
        inds = np.arange(n%d,2*n+1,d)
        inds = inds[inds!=n]
        i2 = real[:,inds].sum(axis=1)
        vu = (((psi-n/tot[d])*ok)**2).sum(axis=1)
        rows.append(np.array([i1-i2-r,i2-hl[inds].sum(),plus+minus,plus-minus,plus,minus,
                              vu,i2-hl[inds].sum()*TRUNC]).T)
    out = np.einsum('sd,dij->sij',ws,np.array(rows))
    assert abs(out[:,:,0]).max()<1.e-6
    print("K1",n,theta,q,"MT",round(mt*TRUNC,4),"max_delta",abs(out[0,:,0]).max(),"r E2 Vmask R plus minus Vunit E2trunc")
    print(np.column_stack((r,out[0,:,1:]))/(mt*TRUNC))

if __name__ == "__main__":
    np.set_printoptions(precision=7,linewidth=150,suppress=True)
    for n in [12000,24000,36000]:
        second(n)
    # Rows: Lambda, Wpp, U, V02, Lambda(1+li'), Lambda(1-li li'),
    # raw 1+li, independent, U extended to prime powers.
    for n in [6000,10000,12000,15000]:
        for th in [.35,.45,.55,.75,.80,.85]:
            first(n,th)
