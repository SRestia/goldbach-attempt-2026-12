"""W03. Exact integration of the piecewise linear derivatives, float64."""
import os
os.environ["OMP_NUM_THREADS"] = "1"
import sys
import numpy as np


def sieve(N):
    mu = np.ones(N+1, dtype=np.int8)
    prime = np.ones(N+1, dtype=bool)
    prime[:2] = False
    mu[0] = 0
    for p in range(2, N+1):
        if prime[p]:
            prime[2*p::p] = False
            mu[p::p] *= -1
            mu[p*p::p*p] = 0
    return mu, prime


def curves(n, mu, prime, modes):
    # Unordered orbits. Both coordinates are odd and squarefree.
    lo = (n+2)//3
    x = np.arange(lo | 1, n//2+1)
    x = x[(mu[x]*mu[n-x]) != 0]
    y = n-x
    h = (np.log(x)+np.log(y))/2
    pair = prime[x] & prime[y]
    spin = mu[x]*mu[y]
    rng = np.random.default_rng(n)
    u = rng.integers(0,2,n+1,dtype=np.int8)*2
    # Each nontrivial P-P orbit gets one endpoint, diagonal gets none.
    u[y[pair]] = 2-u[x[pair]]
    u[x[x==y]] = 0
    u[~prime[:n+1]] = 1
    weights = dict(real=1+(x!=y).astype(int),
                   U=(1+(x!=y).astype(int))*u[x]*u[y],
                   even=1+mu[x]+(x!=y)*(1+mu[y]),
                   mirror=(1+(x!=y).astype(int))*(1-spin))
    # Enumerate ordered divisor pairs in blocks grouped by the two
    # numbers of prime factors. Each squarefree divisor occurs once.
    factors = np.zeros((9, n+1), dtype=np.int32)
    omega = np.zeros(n+1,dtype=np.int8)
    for p in np.flatnonzero(prime[:2*n//3+1]):
        ids = np.arange(p,2*n//3+1,p)
        factors[omega[ids],ids] = p
        omega[ids] += 1
    size = omega[x]+omega[y]
    knots, rows, signs = [], [], []
    for k in np.unique(size):
        ii = np.flatnonzero(size==k)
        z = np.sort(np.vstack((factors[:,x[ii]],factors[:,y[ii]])),axis=0)[-int(k):]
        prod = np.ones((1,len(ii)),dtype=np.int64)
        sig = np.ones(1,dtype=np.int8)
        for p in z:
            prod = np.vstack((prod, prod*p))
            sig = np.r_[sig,-sig]
        i,j = np.nonzero(prod < (x[ii]*y[ii])//prod)
        # prod always divides x*y, hence strict inequality removes central knots.
        knots.append(np.log(prod[i,j])/h[ii[j]])
        rows.append(ii[j].astype(np.int32))
        signs.append(sig[i])
    t, idx, sign = map(np.concatenate,(knots,rows,signs))
    order = np.argsort(t)
    t,idx,sign = t[order],idx[order],sign[order]
    a = 0.5
    start = np.searchsorted(t,a,side='right')-1
    left = t[start:].copy()
    left[0] = a
    length = np.diff(left,append=1.)

    def integrate(c):
        v = np.cumsum(c)[start:]
        w = np.cumsum(c*t)[start:]
        d = 2*(left*v-w)
        jump = 2*v*length
        energy = (1-a)*np.sum(length*((d+jump/2)**2+jump**2/12))
        # Integrate the square of the negative part on each sign interval.
        u0, u1 = np.maximum(-d,0), np.maximum(-(d+jump),0)
        fraction = np.ones_like(d)
        np.divide(u0+u1,abs(jump),out=fraction,where=(d<0)!=((d+jump)<0))
        loss = (1-a)*np.sum(length*fraction*(u0**2+u0*u1+u1**2)/3)
        return np.sum(c[:start+1]*(a-t[:start+1])**2), energy, np.sum(c*(1-t)**2), loss

    for mode in modes:
        wt = weights[mode]
        c = (h*h*wt)[idx]*sign
        S, A, endS, L = integrate(c)
        T, B, endT, M = integrate(c*spin[idx])
        gold = np.sum(wt[pair]*np.log(x[pair])*np.log(y[pair]))
        assert abs(endS+endT-2*gold) < 1.e-7*n
        ratio = (abs(T)+np.sqrt(A)+np.sqrt(B))/S if S>0 else np.inf
        one = (abs(T)+np.sqrt(L)+np.sqrt(B))/S if S>0 else np.inf
        assert mode=='real' or one>=1-1.e-8
        print(f"{n},{mode},{np.sum(wt[pair])},{S/n:.8f},{T/n:.8f},{np.sqrt(A)/n:.8f},{np.sqrt(B)/n:.8f},{ratio:.8f},{gold/n:.8f},{np.sqrt(L)/n:.8f},{one:.8f}",flush=True)


if __name__ == '__main__':
    ns = list(map(int,sys.argv[1:]))
    mu, prime = sieve(max(ns))
    print('n,model,ordered_pairs,S/n,T/n,sqrtA/n,sqrtB/n,ratio,G/n,sqrtL/n,one')
    for n in ns:
        curves(n,mu,prime,['real','U','even','mirror'])
