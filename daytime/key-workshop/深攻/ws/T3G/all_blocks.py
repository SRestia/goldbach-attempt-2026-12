"""All block sign maxima, using the same rough sieve as test_energy.py."""
import math
import numpy as np
from test_energy import sieve

def primes(limit):
    a = np.ones(limit+1, dtype=bool)
    a[:2] = False
    for i in range(2,math.isqrt(limit)+1):
        if a[i]:
            a[i*i::i] = False
    return a

def scale(n):
    p = np.flatnonzero(primes(100000))[1:]
    assert n in [10**7,2*10**7,3*10**7] # no larger prime divisors
    ss = 2*np.prod(1-1/(p-1.)**2)
    v = p[n%p==0]
    return ss*np.prod((v-1.)/(v-2.))*n/(2*math.log(n))

def f(x,h=.02):
    t = (.5-x)/h-1
    rho = (t>=1).astype(float)
    ok = (t>0)&(t<1)
    a = np.exp(-1/t[ok])
    rho[ok] = a/(a+np.exp(-1/(1-t[ok])))
    return (.5-x)*rho

def experiment(n):
    L = math.log(n)
    z = math.exp(.35*L**.8)
    mu, rough = sieve(n,z)
    cap = n//2-1
    lower = int(n**.45)
    assert n**(1/(1.e5*math.log(L))) <= z
    us = np.flatnonzero(rough[:cap//(int(z)+1)+1])
    us = us[us>lower]
    rows, rs = [], []
    for k in np.flatnonzero(rough[:cap//(lower+1)+1]):
        if k < 2:
            continue
        t = np.searchsorted(us, cap//k, side='right')
        r = n-k*us[:t]
        keep = np.flatnonzero(mu[r])
        rows.append(keep.astype(np.int32))
        rs.append(r[keep].astype(np.int32))
    rows, rs = map(np.concatenate,(rows,rs))
    unique, inv = np.unique(rs, return_inverse=True)
    index = np.full(cap+1,-1,dtype=np.int32)
    index[n-unique] = np.arange(len(unique))
    dmax = int(n**.48)
    H = np.zeros((len(unique),dmax.bit_length()))
    H[:,0] = .5
    mass = np.full(len(unique),.5)
    for d in np.flatnonzero(mu[:dmax+1]).tolist():
        if d==1:
            continue
        pos = index[n%d::d]
        pos = pos[pos>=0]
        term = f(math.log(d)/np.log(unique[pos].astype(float)))
        H[pos,d.bit_length()-1] += mu[d]*term
        mass[pos] += np.abs(term)
    del index
    H = H[:,np.any(H!=0,axis=0)]
    # Independent spot checks for H with direct divisor enumeration.
    for i in np.linspace(0,len(unique)-1,30,dtype=int):
        r = int(unique[i])
        direct = sum(mu[d]*float(f(np.array([math.log(d)/math.log(r)]))[0])
                     for d in range(1,math.isqrt(r)+1) if r%d==0)
        assert abs(direct-H[i].sum())<1.e-10
    m = H.shape[1]
    signs = (1-2*((np.arange(1<<(m-1))[:,None]>>np.arange(m))&1)).astype(float)
    P = primes(int(us[-1]))[us]
    M = scale(n)
    def mx(mat):
        return np.max(((signs@mat)*signs).sum(axis=1))
    def row_sums(arr):
        return np.stack([np.bincount(rows,weights=col[inv],minlength=len(us)) for col in arr.T],axis=1)
    S = row_sums(H*mu[unique,None])
    assert np.all(mass+1.e-12 >= np.abs(H).sum(axis=1))
    Abs = row_sums(mass[:,None])[:,0]
    for name,lo in [('tail', lower),('half',math.isqrt(n))]:
        w = (us>lo)*us/n**2
        gram = S.T@(S*w[:,None])
        wt = np.bincount(inv,weights=w[rows],minlength=len(unique))
        diag = H.T@(H*wt[:,None])
        a = np.sum(Abs**2*w)
        q = mx(gram)
        off = mx(gram-diag)
        d = mx(diag)
        p = us[P&(us>lo)]
        C = np.sum(np.log(p)**2/p)
        actual = np.abs(np.log(p)@S[P&(us>lo)]).sum()/M
        bd = n*math.sqrt(C*q)/M
        assert q<=a+1.e-12 and actual<=bd+1.e-12
        print(f'{n} {name} blocks={m} Q={q:.8g} Qdiag={d:.8g} Qoff={off:.8g} Qabs={a:.8g} Q/diag={q/d:.4f} abs/diag={a/d:.3f} L4Q={L**4*q:.4f} Dpart/M={actual:.5f} CS/M={bd:.5f}',flush=True)

if __name__=='__main__':
    for n in [10000000,20000000,30000000]:
        experiment(n)

