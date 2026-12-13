"""RG6 independent finite check. Run with python -B verify.py."""
import os
for name in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ[name] = "1"
from math import log, exp, isqrt, e
import numpy as np


def run(N):
    L = log(N)
    z, y = exp(.35*L**.8), exp(L/(30000*log(L)))
    assert 1 < y < 2 and 2 < z
    P = np.ones(N, bool)
    P[:2] = False
    for d in range(2, isqrt(N)+1):
        if P[d]:
            P[d*d::d] = False
    primes = np.flatnonzero(P)
    small = primes[primes <= isqrt(N)]
    # Factor out primes up to sqrt(N), retaining their multiplicity and the final prime.
    rest = np.arange(N)
    mu = np.ones(N, np.int8)
    least = rest.copy()
    rng = np.random.default_rng(N)
    independent = 2*rng.integers(0, 2, N, dtype=np.int8)-1
    U = independent.copy()
    pairs = primes[(primes < N//2) & P[N-primes]]
    U[N-pairs] = -U[pairs]
    U[N//2] = -1
    assert not np.any((U[primes] == 1) & (U[N-primes] == 1) & P[N-primes])
    chi = np.ones((2,N), np.int8)
    colour = np.stack([U,independent])
    for p in small[::-1]:
        least[p::p] = p
        mu[p::p] *= -1
        mu[p*p::p*p] = 0
        power = int(p)
        while power < N:
            rest[power::power] //= p
            chi[:,power::power] *= colour[:,p,None]
            power *= int(p)
    big = rest > 1
    mu[big] *= -1
    chi[:,big] *= colour[:,rest[big]]
    m = np.arange(1,N//2,2)
    r = N-m
    eligible = (least[r] > z) & (mu[r] != 0)
    logs = np.log(r)
    # Dyadic d contributions, computed in residue classes of m.
    J = isqrt(N).bit_length()
    H = np.zeros((J,len(r)))
    for d in range(1,isqrt(N)+1,2):
        if not mu[d] or (d>1 and least[d]<=z):
            continue
        pos = slice(((N-1)*pow(2,-1,d)) % d,None,d)
        x = .5-log(d)/logs[pos]
        t = np.clip(x/.02-1, 1e-12,1-1e-12)
        H[d.bit_length()-1,pos] += mu[d]*x/(1+np.exp(np.clip(1/t-1/(1-t),-700,700)))
    H[:,~eligible] = 0
    A = H*mu[r]
    # Finite perturbation only. No AP or two-log matching asserted here.
    cutoff = N**.49
    prime_free = rest[m] <= cutoff
    for p in small[small > cutoff]:
        prime_free[(p-1)//2::p] = False
    mask = eligible & (m%3 == 0) & (m>3) & prime_free & (rest[r] > r**.54) & (~P[r//rest[r]]) & (r//rest[r]>1)
    assert np.all(abs(A[:,mask].sum(axis=0)) < 1e-13)
    eta = 1+.5*mu[r]*mask
    assert np.all(eta[P[m] | P[r]] == 1)
    merged = A.sum(axis=0)
    assert np.max(abs((eta-1)*merged))<1e-13
    # nu = mu^2 - (1+chi)(mu^2-mu). Used only on squarefree r.
    nu = 1-(1+chi[:,r])*(1-mu[r])
    D = []
    pp = primes[1:]
    S = 2*np.prod(1-1./(pp-1)**2)*np.prod(1+1./(pp[N%pp==0]-2))
    for source,twist in [(1,mu[r]),(1+U[m],nu[0]),(1+independent[m],nu[1])]:
        D.append(abs(H @ (np.log(m)*P[m]*source*twist)).sum())
    q0 = 2**int(log(cutoff,2))
    q1 = 2**int(log(N/(2*y),2))
    qp = isqrt(isqrt(N**3))
    a1 = least[r]
    semi = P[r//a1] & (a1<=r//a1//a1) & (np.log(a1)>=logs/(1+2*e))
    g = semi.astype(int)-P[r]
    def row_sum(data,q):
        # odd n in (q,2q], usable a odd, a>=3
        start = q+1+(q%2)
        count = (2*q-start)//2+1
        out = np.zeros((*data.shape[:-1],count))
        for a in range(3,(N//2-1)//start+1,2):
            sl = data[..., (start*a-1)//2::a][...,:count]
            out[...,:sl.shape[-1]] += sl
        return out
    vg = qp*(row_sum(g,qp)**2).sum()/4
    vp = qp*(row_sum(abs(g),qp)**2).sum()/4
    dg = qp*row_sum(abs(g),qp).sum()/4
    v = diag = prime = agg = shadow = opposite = proj = 0.
    q = q0
    while q <= q1:
        rows = row_sum(A,q)
        diff = row_sum(A*(eta-1),q)
        assert not np.any(row_sum((nu[0]!=nu[1]).astype(int),q))
        n = np.arange(q+1,2*q+1,2)
        use = P[n] & (n>cutoff) & (n<N/(2*y))
        assert not np.any(diff[:,use])
        v += q*(rows**2).sum()
        diag += q*row_sum((A*A).sum(axis=0),q).sum()
        prime += q*(rows[:,use]**2).sum()
        agg += q*(rows.sum(axis=0)**2).sum()
        shadow += q*((rows+diff)**2).sum()
        opposite += q*((rows-diff)**2).sum()
        if use.any():
            w = np.log(n[use])
            proj += q*((rows[:,use]@w)**2).sum()/(w@w)
        q *= 2
    factor = L**5.2/N**2
    assert proj <= prime+1e-6 and prime <= v+1e-6
    print(N, int(mask.sum()), *(f"{x:.6f}" for x in
            (v*factor,(v-diag)*factor,prime/v,proj/v,agg/v,(max(shadow,opposite)-v)*factor,
             vg*factor,(vg-dg)*factor,vp*factor,*[d*2*L/N/S for d in D])))


if __name__ == "__main__":
    print("N changed Vnorm offnorm prime/V projection/V merged/V delta_norm probe probe_off plus D/M(true,U,independent)")
    for center in (66120, 262144, 1048576, 1123564, 2042040, 4194304):
        run(center)
