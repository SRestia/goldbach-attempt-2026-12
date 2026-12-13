"""Independent finite checks. Run D:/anaconda/python.exe -I -B -X utf8 check_chld.py."""
import math as m
import time
import numpy as np


def sieve(n):
    mu, lam, primes = [1]*(n+1), [0.]*(n+1), []
    mu[0] = 0
    composite = bytearray(n+1)
    for p in range(2, n+1):
        if composite[p]:
            continue
        primes.append(p)
        for k in range(p, n+1, p):
            mu[k] *= -1
            composite[k] = 1
        for k in range(p*p, n+1, p*p):
            mu[k] = 0
        v = p
        while v <= n:
            lam[v] = m.log(p)
            v *= p
    return mu, lam, primes


def weight(x):
    def step(t):
        if t <= 0 or t >= 1:
            return float(t >= 1)
        return .5 + .5*m.tanh(.5*(1/(1-t)-1/t))
    return step((x-.405)/.045)*step((.695-x)/.111)


def phase(x):
    return np.exp((2j*m.pi)*x)


errors = {}
def check(name, a, b):
    err = float(np.max(np.abs(np.asarray(a)-b), initial=0))
    assert err < 1.e-8, (name,err)
    errors[name] = max(err, errors.get(name,0))


def test(N):
    M = m.sqrt(N)
    P = m.ceil(M)
    I = range(m.ceil(.75*M), m.floor(.8*M)+1)
    Q = [q for q in I if mu[q] and m.gcd(q,N)==1]
    a = np.arange(-(P//2), P-P//2)
    assert not (np.abs(a)>M**.96).any()
    # Non-vacuous toy band. No inference on the original high-frequency size.
    a = a[np.abs(a)>P//5]
    count, pair_count, overlap, maxima, chosen, cut = 0,0,0,[],[],[]
    for idx,q in enumerate(Q):
        k = np.arange(1,P+1)
        mk = np.array([mu[t]*weight(t/M) if m.gcd(t,q*N)==1 else 0. for t in range(1,P+1)])
        A = np.fft.fft(np.roll(mk,1))[a]
        check("DFT",A,np.sum(mk*phase(-np.outer(a,k)/P),axis=1))
        pairs = [(d,l) for d in Q if m.gcd(q,d)==1 for l in I
                 if lam[l] and m.gcd(l,N)==1]
        if not pairs:
            continue
        d,l = np.array(pairs).T
        n = d*l
        t = (N-n)%q
        b = np.arange(q)
        u = (phase(np.outer((N-n)/(q*P),a))*A).sum(axis=1)/P
        c = u*np.array([mu[x]*lam[y] for x,y in pairs])
        mat = c[:,None]*phase(np.outer(t,b)/q)/q
        r = b*N%q
        inv_d = np.array([pow(x,-1,q) for x,y in pairs])
        orig = c[:,None]*phase(((np.outer(inv_d,r)-np.outer(l,b))%q)/q)/q
        check("r-to-b",orig,mat[np.arange(len(n))[:,None],np.outer(inv_d,b)%q])
        physical = c*(t==0)
        check("orthogonality",mat.sum(axis=1),physical)
        ys = np.unique(np.r_[0,n,N-1])
        prefix = (ys[:,None]>=n)
        actual = (prefix*physical).sum(axis=1)
        check("all cutoffs",(prefix*orig.sum(axis=1)).sum(axis=1),actual)
        pos = int(np.argmax(abs(actual)))
        best = actual[pos]
        maxima.append(float(abs(best)))
        chosen.append(best)
        cut.append(int(ys[pos]))
        for run,(y,D) in enumerate([(N-1,M/m.log(N)**11),(int(ys[pos]),2.),
                                    (int(ys[1+(3*idx+1)%(len(ys)-1)]),1.)]):
            H = (1, 9, int(M**.92))[run]
            start = (3*q//5, q-4, (idx*19+5)%q)[run]
            J = (start+np.arange(H))%q
            band = (np.subtract.outer(b,b)-start)%q < H
            w = mat*(n<=y)[:,None]
            S = w.sum()
            B = w.sum(axis=0)
            C = np.array([(np.roll(B,-h)*B.conj()).sum() for h in b])
            check("120",C.sum(),abs(S)**2)
            check("band",C[J].sum(),np.outer(B,B.conj())[band].sum())
            flags = sum(2**j*(np.abs(np.subtract.outer(z,z))<=bound)
                        for j,(z,bound) in enumerate([(d,D),(l,D),(n,M*D)]))
            # Independently sum the b2 variable after fixing h=b1-b2.
            cc = np.outer(c*(n<=y),np.conj(c)*(n<=y))
            fixed = cc*(t[:,None]==t[None,:])*phase(np.outer(t,J)/q).sum(axis=1)[:,None]/q
            full = cc*np.outer(t==0,t==0)
            p = physical*(n<=y)
            check("physical pair",full,np.outer(p,p.conj()))
            # Direct evaluation of all disjoint cells, including overlaps.
            cells = np.zeros((8,2),complex)
            for f in np.unique(flags):
                mask = (flags==f)
                matrix = np.einsum("ib,ic->bc",w,np.einsum("ij,jc->ic",mask,w.conj()))
                cells[f] = matrix[~band].sum(),matrix[band].sum()
                check("16 cells",cells[f,1],fixed[mask].sum())
                check("16 cells",cells[f,0],(full-fixed)[mask].sum())
            removed = [cells[[1,3,5,7]].sum(),cells[[2,6]].sum(),cells[4].sum(),cells[0,1]]
            check("125 partition",cells[0,0]+sum(removed),abs(S)**2)
            check("125 remainder",cells[0,0],(full-fixed)[flags==0].sum())
            overlap += int(abs(cells[1:,1].sum())>1.e-9)
            pair_count += int(np.count_nonzero((flags==0)&(abs(full)>1.e-9)))
            count += 1
    beta = np.exp(-1j*np.angle(chosen))
    check("dual",sum(beta*chosen),sum(maxima))
    print("toy",N,"q",len(Q),"cuts",cut,"cases",count,"nonzero overlaps",overlap,
          "far physical pairs",pair_count,"T1,T2",sum(maxima),sum(x*x for x in maxima))
    return count,overlap,pair_count


def local():
    cases = 0
    for p in [2,3,5,7,11,13,17,19]:
        pp = p*p
        for N in [1,p,pp]:
            # Fix a unit ell, so d is determined by q,k and N modulo p^2.
            total = sum((q*k)%pp!=0 and (N-q*k)%pp!=0 and (N%p!=0 or (q*k)%p!=0)
                        for q in range(pp) for k in range(pp))
            assert total == (p**4-4*p*p+3*p if N%p else pp*(p-1)**2)
            cases += 1
    print("local cases",cases)


def full_mass(M):
    N = M*M
    I = range((3*M+3)//4,4*M//5+1)
    qs = [q for q in I if mu[q] and m.gcd(q,N)==1]
    ls = [l for l in I if lam[l] and m.gcd(l,N)==1]
    mass, count = 0.,0
    for q in qs:
        for l in ls:
            if m.gcd(l,q)!=1:
                continue
            d = I.start + (N*pow(l,-1,q)-I.start)%q
            if d not in I or not mu[d] or m.gcd(d,N)!=1:
                continue
            k = (N-d*l)//q
            if mu[k] and m.gcd(k,q*N)==1:
                count += 1
                mass += lam[l]
    pi = m.prod(1-1/p for p in primes if N%p==0)
    main = m.log(16/15)/400*m.prod(1-4/p**2+3/p**3 for p in primes if N%p)
    ratio = mass/(N*pi*pi)
    print(f"full N={N} count={count} normalized={ratio:.10g} product_100000={main:.10g} quotient={ratio/main:.5f}")


if __name__ == "__main__":
    start_time = time.perf_counter()
    mu,lam,primes = sieve(100000)
    assert len(primes)==9592
    results = np.sum([test(N) for N in [63562,65536,81922,102728,131686,166876]],axis=0)
    assert (results>0).all()
    print("cases, overlaps, far pairs",results,"max errors",errors)
    local()
    for M in [8192,16384,32768,49152,65536]:
        full_mass(M)
    print(f"elapsed {time.perf_counter()-start_time:.3f}s")
