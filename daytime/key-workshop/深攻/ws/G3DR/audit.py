"""G3DR: dyadic arithmetic checks, not finite zero sums. Run python -B audit.py."""
import os
os.environ["OMP_NUM_THREADS"] = os.environ["OPENBLAS_NUM_THREADS"] = "1"
import csv
import math
from decimal import Decimal as D, getcontext
import numpy as np
from scipy.interpolate import BSpline

getcontext().prec = 40
S = 1.320323631693739  # diagnostic only; independent bounds below


def sieve(n):
    sp = np.zeros(n, dtype=np.int32)
    for p in range(2, math.isqrt(n-1)+1):
        if not sp[p]:
            v = sp[p::p]
            v[v == 0] = p
    primes = np.flatnonzero(sp[2:] == 0)+2
    sp[primes] = primes
    sp[1] = n
    return sp, primes


def mobius(x, sp):
    t = x.copy()
    mu = np.ones(len(t), dtype=np.int8)
    li = mu.copy()
    while True:
        ix = np.flatnonzero(t > 1)
        if not len(ix):
            return mu, li
        d = sp[t[ix]]
        t[ix] //= d
        li[ix] *= -1
        mu[ix] *= -1
        mu[ix[sp[t[ix]] == d]] = 0


def kernel(v, L):
    a = math.log(2)
    n = math.ceil(20*math.log(L))
    b = a/8
    scale = n/(2*b)
    x = (v-a/2+b)*scale
    mid = (x > 0) & (x < n)
    J = (x >= n).astype(float)
    # b(v) is the scaled density of n uniforms on [0,1].
    spline = BSpline.basis_element(np.arange(n+1))
    B1 = math.exp(-a/2)*(math.sinh(b/n)/(b/n))**n
    c = 1-.5/B1
    J[mid] = spline.antiderivative()(x[mid])-c*scale*spline(x[mid])
    return J


def test(k):
    N = 2**k
    sp, primes = sieve(N)
    L = math.log(N)
    M = S*N/(2*L)
    z = math.exp(.35*L**.8)
    r = np.flatnonzero(sp[N//2+1:] > z)+N//2+1
    mu, _ = mobius(r, sp)
    r, mu = r[mu != 0], mu[mu != 0]
    m = N-r
    pm, pr = sp[m] == m, sp[r] == r
    mm, lm = mobius(m, sp)
    H = np.full(len(r), .5)
    # h=10^-1200. For d^2!=r the transition distance is >= 1/(2NL).
    for d in range(2, math.isqrt(N)+1):
        if sp[d] <= z:
            continue
        md = mobius(np.array([d]), sp)[0][0]
        if not md:
            continue
        i = np.flatnonzero((r > d*d) & (r % d == 0))
        H[i] += md*(.5-math.log(d)/np.log(r[i]))
    assert np.max(abs((1-mu)*H-pr)) < 1e-12
    A = mu*H
    raw = (1.5*mu-.5*mm)*H
    fix = (mu-.95*mm*(~pr))*H
    tag = (~pr) & (sp[r] <= z*z) & (sp[r//sp[r]] > 2*sp[r])
    t = np.flatnonzero(tag)
    f = .5-np.log(sp[r[t]])/np.log(r[t])
    assert np.all(f > 0)
    flip = A.copy()
    flip[t] += -lm[t]*(.5+f)-mu[t]*(.5-f)
    assert np.array_equal(abs(-lm[t]*f), abs(-mu[t]*f))
    assert np.array_equal(abs(-lm[t]*.5), abs(mu[t]*.5))
    for col in (raw, fix, flip):
        assert np.all(col[pr & pm] == A[pr & pm])
    assert np.all(flip[pr] == A[pr]) and np.all(fix[pr] == A[pr])
    w = np.log(m)*pm
    # Coherent deletion of double primes, and independent left thinning.
    u = w*(~pr)
    rand = w*2*np.random.default_rng(N).integers(0, 2, len(w))
    # For dyadic N, N/Q < 1 here, all nonprincipal even characters remain.
    assert L < 20*math.log(L)*math.log(math.log(L))
    odd = primes[1:]
    odd = odd[odd < N]
    pp, logs = [odd], [np.log(odd)]
    for e in range(2, k+1):
        p = odd[odd <= int(N**(1/e)+1.e-6)]
        if len(p) == 0:
            break
        pp.append(p**e)
        logs.append(np.log(p))
    pp = np.concatenate(pp)
    wt = np.concatenate(logs)*kernel(np.log(N/pp), L)
    near = np.maximum(pp,N-pp)
    loc = np.searchsorted(r,near)
    ok = r[loc.clip(max=len(r)-1)] == near
    def proj(x):
        return (np.dot(x[loc[ok]],wt[ok])-4*x.sum()/N*wt.sum())/M
    data = dict(k=k, z=int(z), pairs=int((pm & pr).sum()), tagged=int((pm & tag).sum()),
                P=w[pr].sum()/M, O=w@H/M, true=w@A/M, D5=w@raw/M,
                fixed=w@fix/M, flip=w@flip/M, V=u@A/M, random=rand@A/M,
                T_true=proj(A), T_D5=proj(raw), T_fixed=proj(fix), T_flip=proj(flip))
    assert abs(data["true"]+data["P"]-data["O"]) < 1.e-11
    assert abs(data["fixed"]-data["true"]-.95*(data["O"]-.5*data["P"])) < 1.e-11
    print(" ".join(f"{x}={v:.6f}" if isinstance(v,float) else f"{x}={v}" for x,v in data.items()))
    return data


def check_integer(k, zfloor, row):
    """Independent fixed point enclosure of B/M. Integer endpoints scaled by q."""
    N, q = 2**k, 10**15
    def logi(a):
        # Decimal.ln is correctly rounded to 40 significant digits
        t = int(D(a).ln()*q)
        return t-1,t+2
    ll, lh = logi(N)
    zl, zh = logi(zfloor)[1], logi(zfloor+1)[0]
    assert zl**5*20**5 < 7**5*ll**4*q and zh**5*20**5 > 7**5*lh**4*q
    assert 1000*N*lh < q*10**1200
    isp = bytearray(b'\1')*N
    isp[0:2] = b'\0\0'
    for i in range(2,math.isqrt(N)+1):
        if isp[i]:
            isp[i*i::i] = bytes((N-1-i*i)//i+1)
    small = [i for i in range(2,math.isqrt(N)+1) if isp[i]]
    slo = shi = 2*q
    for p in range(3,100001):
        if isp[p]:
            v = (p-1)**2
            slo = slo*(v-1)//v
            shi = shi*(v-1)//v+1
    slo = slo*(99998)//99999
    assert slo < S*q < shi
    totals = [[0,0] for _ in range(4)]
    for m in range(3,N//2,2):
        if not isp[m]:
            continue
        r = b = N-m
        fac = []
        for p in small:
            if p*p > b:
                break
            if b%p == 0:
                b //= p
                if p <= zfloor or b%p == 0:
                    break
                fac.append(p)
        if not isp[b] or b <= zfloor or (fac and b == fac[-1]) or math.prod(fac)*b != r:
            continue
        fac.append(b)
        mu = (-1)**len(fac)
        divisors = [(1,1)]
        for p in fac:
            divisors += [(d*p,-s) for d,s in divisors]
        rl,rh = logi(r)
        h = q//2
        for d,s in divisors:
            if d > 1 and d*d < r:
                h += s*(q//2-logi(d)[0]*q//rh)
        # H and f evaluated with absolute error < 4 units per divisor.
        assert rl > q*9 and len(fac) <= 6
        a = mu*h
        flip = a
        if len(fac)>1 and fac[0] < zfloor**2+2*zfloor+1 and fac[1]>2*fac[0]:
            pl,ph = logi(fac[0])
            if ph**5*20**5 < 14**5*ll**4*q:
                f = q//2-pl*q//rh
                flip += q//2+f-mu*(q//2-f)
            else:
                assert pl**5*20**5 > 14**5*lh**4*q
        wl,wh = logi(m)
        for bounds,c in zip(totals,[a,(3*mu+1)*h//2,a+19*h*(not isp[r])//20,flip]):
            bounds[0] += min(wl*(c-1000),wh*(c-1000))
            bounds[1] += max(wl*(c+1000),wh*(c+1000))
    for name,(lo,hi) in zip(("true","D5","fixed","flip"),totals):
        out = [2*x*l*10**6//(q*q*N*s) for x in (lo,hi) for l in (ll,lh) for s in (slo,shi)]
        print(k,name,"B/M in millionths", min(out),max(out)+1)
        assert min(out) <= row[name]*10**6 <= max(out)+1


if __name__ == "__main__":
    with open("checks.csv","w",newline="",encoding="utf-8") as fh:
        for k in (16,18,20,22):
            row = test(k)
            if k == 16:
                writer = csv.DictWriter(fh,fieldnames=row.keys())
                writer.writeheader()
            writer.writerow(row)
            if k in (18,20,22):
                check_integer(k,row["z"],row)
