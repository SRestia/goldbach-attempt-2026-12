"""Run with python -B check_rg3.py. Integer certificates and a separate FFT diagnostic."""
import os
os.environ["OMP_NUM_THREADS"] = os.environ["OPENBLAS_NUM_THREADS"] = "1"
import math
import csv
import numpy as np
from scipy.interpolate import BSpline
from functools import lru_cache

Q = 10**15


def log_ratio(a, b):
    """Approximate Q log(a/b), b <= a <= 2b, within one integer."""
    assert b <= a <= 2*b
    u, v = a-b, a+b
    x, y = u, v
    val = 0
    for j in range(1, 38, 2):
        val += 2*Q*10**6*x//(y*j)
        x *= u*u
        y *= v*v
    return (val+500000)//10**6


L2 = log_ratio(2, 1)


@lru_cache(None)
def ln(a):
    k = a.bit_length()-1
    return k*L2+log_ratio(a, 1 << k)


def check_cuts(N, n, lo, hi):
    L = ln(N)
    for b, c in [(lo, 7), (hi, 14)]:
        assert (20*(ln(b)+25))**5 < c**5*Q*(L-25)**4
        assert (20*(ln(b+1)-25))**5 > c**5*Q*(L+25)**4
    # Compare 8 log(L) to n using L in [8,16).
    for e in [-25, 25]:
        v = 3*L2+log_ratio(L+e, 8*Q)
        assert (n-1)*Q < 8*(v-5) < 8*(v+5) < n*Q


def sieve(N):
    sp = np.zeros(N, np.int32)
    for i in range(2, math.isqrt(N-1)+1):
        if sp[i] == 0:
            v = sp[i*i::i]
            v[v == 0] = i
    p = np.flatnonzero(sp[2:] == 0)+2
    sp[p] = p
    assert p[0] == 2 and np.array_equal(p,np.flatnonzero(sp == np.arange(N))[1:])
    return sp, [int(x) for x in p]


def singular(primes):
    lo = hi = 2*Q
    for p in primes[1:]:
        if p > 100000:
            break
        d = (p-1)**2
        lo = lo*(d-1)//d
        hi = (hi*(d-1)+d-1)//d
    return lo*99998//99999, hi


def even_recheck(N, lo, hi, sp, primes):
    # Two diagnostic columns per model. Reproduce the old prime list,
    # then include all odd prime powers in the corrected projection.
    L = math.log(N)
    M = 1.320323631693739*N/(2*L)
    r = np.flatnonzero(sp[N//2+1:N]>lo)+N//2+1

    def signs(x):
        b = x.copy()
        li = np.ones(x.size,dtype=np.int8)
        sqf = np.ones(x.size,dtype=bool)
        while np.any(b>1):
            ix = np.flatnonzero(b>1)
            q = sp[b[ix]]
            b[ix] //= q
            sqf[ix] &= sp[b[ix]] != q
            li[ix] *= -1
        return li*sqf, li

    mu = signs(r)[0]
    r,mu = r[mu!=0],mu[mu!=0]
    m = N-r
    mm,li = signs(m)
    H = np.full(r.size,0.5)
    for d in range(lo+1,math.isqrt(N)+1):
        if sp[d] <= lo:
            continue
        ix = np.flatnonzero((r%d==0)&(r>d*d))
        H[ix] += signs(np.array([d]))[0][0]*(0.5-math.log(d)/np.log(r[ix]))
    A = mu*H
    alt = A.copy()
    tag = np.flatnonzero((sp[r]<r)&(sp[r]<=hi)&(sp[r//sp[r]]>2*sp[r]))
    f = .5-np.log(sp[r[tag]])/np.log(r[tag])
    alt[tag] += -li[tag]*(.5+f)-mu[tag]*(.5-f)
    models = dict(true=A,D5=(1.5*mu-.5*mm)*H,
                  fix=(mu-.95*(sp[r]<r)*mm)*H,flip=alt)
    p = np.array(primes[1:])
    p = p[p<N]
    a = math.log(2)
    n = math.ceil(20*math.log(L))
    spline = BSpline.basis_element(np.arange(n+1))
    c = 1-.5*math.exp(a/2)*(a/(8*n)/math.sinh(a/(8*n)))**n
    data = {}
    for label,base in [('old',p[p>math.isqrt(N-1)][1:]),('all',p)]:
        mass = np.zeros(N//2)
        q = base.copy()
        while len(q):
            x = (np.log(N/q)-3*a/8)*4*n/a
            J = (x>=n).astype(float)
            ix = (x>0)&(x<n)
            J[ix] = spline.antiderivative()(x[ix])-4*n*c/a*spline(x[ix])
            np.add.at(mass, np.minimum(q,N-q), np.log(base)*J)
            q = q*base
            base,q = base[q<N],q[q<N]
        weights = (mass[m]-4*mass.sum()/N)/M
        for name,vec in models.items():
            data[label+'_'+name] = float(weights@vec)
    return data


def verify(N, n, lo, hi, sp, primes, S):
    check_cuts(N, n, lo, hi)
    L = ln(N)
    # n independent uniforms of width 1/(16 n). Exact integer spline numerator.
    den = math.factorial(n)*N**n
    coef = [(-1)**j*math.comb(n, j) for j in range(n+1)]

    def window(a):
        b = min(a, N-a)
        if 32*b <= N:
            return 0
        if 32*b >= 3*N:
            return den
        x = n*(32*b-N)//2
        t = sum(coef[j]*(x-N*j)**n for j in range(x//N+1))
        assert 0 <= t <= den
        return t

    t = {}
    for p in primes[1:]:
        if p >= N:
            break
        a = p
        while a < N:
            if 32*min(a,N-a)>N:
                t[a] = window(a)*ln(p)
            a *= p
    scale = den*Q
    rng = np.random.default_rng(N)
    take = {}
    truepairs = 0
    bsum = flip = mass = bad = gold = 0
    marked = 0
    for p in primes[1:]:
        if p >= N//2:
            break
        r = N-p
        take[p] = int(rng.integers(2))
        if sp[r] == r:
            take[r] = 1-take[p]
            truepairs += 1
            gold += ln(p)
        k = int(sp[r])
        if k <= lo:
            continue
        b = r
        divisors = [(1,1)]
        while b > 1:
            q = int(sp[b])
            b //= q
            if b % q == 0:
                break
            divisors += [(d*q,-s) for d,s in divisors]
        else:
            mu = divisors[-1][1]
            assert len(divisors) <= 64
            H = sum(s*(Q//2-Q*ln(d)//ln(r)) for d,s in divisors if d*d<r)
            assert abs((1-mu)*H-Q*int(k == r)) < 1024
            A = mu*H
            w = ln(p)
            bsum += w*A
            if k <= hi and k < r and sp[r//k] > 2*k:
                f = Q//2-Q*ln(k)//ln(r)
                assert f > 0
                marked += 1
                mass += w*abs(A)
                # For m=p the new two terms are +1/2, +f.
                A += Q//2+f-mu*(Q//2-f)
                bad += w
            flip += w*A
    for p in primes[1:]:
        if p >= N:
            break
        if p not in take:
            take[p] = int(rng.integers(2))
    unit = {a: 2*ta*take[a] for a,ta in t.items() if sp[a] == a}
    fft_error = 0.0
    result = dict(N=N,n=n,pairs=truepairs,marked=marked)

    # Representatives 5^j and -5^j of the units modulo 2^k.
    for name, v in [('real', t), ('U', unit)]:
        D = sum(x*x for x in v.values())
        R = sum(x*v.get(N-a,0) for a,x in v.items())
        a = 1
        E = 0
        vec = np.empty(N//4)
        for j in range(N//4):
            x = v.get(a,0)-v.get(N-a,0)
            E += x*x
            vec[j] = x/scale
            a = 5*a % N
        assert a == 1 and D-E == R
        if name == 'U':
            assert R == 0
        fft = np.fft.fft(vec)
        calc = float(np.mean(abs(fft)**2))/N
        fft_error = max(fft_error, abs(calc-E/(N*scale**2)))
        assert fft_error < 1e-10
        result[name+'_diag'] = D/(N*scale**2)
        result[name+'_odd'] = E/(N*scale**2)
        result[name+'_gap'] = R/(N*scale**2)
        if name == 'real':
            # log error < 25/Q and logs <=16. Directed bounds on R/(N*S).
            err = 1000*N*den**2*Q
            result['ratio_lo'] = 10**5*(R-err)//(N*den**2*Q*S[1])
            result['ratio_hi'] = 1+10**5*(R+err)//(N*den**2*Q*S[0])
    for key, x in [('B',bsum),('flip',flip),('tagmass',mass),('weight',bad*Q),('P',gold*Q)]:
        # Absolute error per summand <= 40000/Q. All quantities here in Q^2 units.
        eps = 40000*Q*len([p for p in primes if p<N//2])
        bounds = [10**5*2*a*l//(N*s*Q**2)
                  for a in [x-eps,x+eps] for l in [L-25,L+25] for s in S]
        result[key+'_lo'] = min(bounds)
        result[key+'_hi'] = max(bounds)+1
    result['fft_err'] = fft_error
    result.update(even_recheck(N,lo,hi,sp,primes))
    print(result,flush=True)
    return result


if __name__ == '__main__':
    sp, primes = sieve(2**22)
    S = singular(primes)
    print("S scaled interval", S)
    cases = [(16,20,11,121),(18,21,13,194),(20,22,17,309),(22,22,22,487)]
    rows = [verify(2**k,n,lo,hi,sp,primes,S) for k,n,lo,hi in cases]
    with open("checks.csv","w",newline="",encoding="utf-8") as out:
        writer = csv.DictWriter(out, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
