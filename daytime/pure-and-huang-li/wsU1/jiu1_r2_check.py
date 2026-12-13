"""Finite checks for round 2. All output goes to stdout.

The constant bounds use rational arithmetic, rounding each rectangle upward.
The dyadic interval scans use floating point FFT, round convolution values to
integers, and independently recompute selected rows from the even Omega set.
"""
from fractions import Fraction as F
import math
import json

import numpy as np
from scipy.fft import rfft, irfft


def log_bounds(u, terms=10):
    assert u >= 1
    t = (u-1)/(u+1)
    q = t*t
    v = t
    ans = F(0)
    for k in range(terms):
        ans += 2*v/(2*k+1)
        v *= q
    return ans, ans + 2*v/((2*terms+1)*(1-q))


def constants():
    alpha = F(249, 500)
    a = alpha/4
    b = F(1, 3)
    pieces = 4096
    dx = (b-a)/pieces
    grid = 10**14
    bound = 0
    for j in range(pieces):
        x = a+j*dx
        value = log_bounds(2-3*x)[1] / (x*(1-x))
        bound += math.ceil(grid*value)
    c_upper = F(bound,grid)*dx
    log_lower = log_bounds(3*(3*alpha-1))[0]
    k_lower = (log_lower-c_upper)/(2*alpha)
    assert log_lower > F(393, 1000) and c_upper < F(366, 1000)
    assert k_lower > F(27, 1000)
    return dict(rectangles=pieces, C_upper=str(c_upper),
                logarithm_lower=str(log_lower), K_lower=str(k_lower),
                K_lower_decimal=float(k_lower))


def factor_tables(n):
    omega = np.zeros(n+1, np.int16)
    prime = np.ones(n+1, bool)
    prime[:2] = False
    for p in range(2, n+1):
        if prime[p]:
            prime[p*p::p] = False
            pp = p
            while pp <= n:
                omega[pp::pp] += 1
                pp *= p
    return prime, omega


def ceil_radical(x, power, den):
    # Exact ceiling of x**(power/den), including endpoint equalities.
    r = int(x**(power/den))
    while r**den < x**power:
        r += 1
    while (r-1)**den >= x**power:
        r -= 1
    return r


def weights(x, prime):
    z = ceil_radical(x,249,2000)
    y = ceil_radical(2*x,1,3)
    dmax = ceil_radical(x,249,500)
    if dmax**500 > x**249:
        dmax -= 1
    p = np.flatnonzero(prime)
    rs = p[(p>=z)&(p<y)].tolist()
    ss = p[p>=y].tolist()
    twice_triples = np.zeros(2*x+1, np.int32)
    for r in rs:
        for s in ss:
            if r*s*y>2*x:
                break
            for t in ss:
                v = r*s*t
                if v>2*x:
                    break
                twice_triples[v] += 1
    assert twice_triples.max() <= 2
    return dmax,z,y,[prime.astype(np.int32)*2,twice_triples]


def direct_delta(N, dmax, w, omega):
    # No prime test on N-v. Use the set of even-Omega composites explicitly.
    answer = 0
    for col in w:
        for d in range(1,dmax+1):
            n = np.arange(d, N, d)
            values = col[N-n]
            even_composite = (n>1) & (omega[n]%2==0)
            J = 2*int(values[even_composite].sum()) - int(values.sum())
            if d==1:
                J += 2*int(col[N-1])
            answer += abs(J)
    return answer


def interval(x):
    prime, omega = factor_tables(2*x)
    dmax,z,y,w = weights(x,prime)
    nfft = 4*x
    transforms = [rfft(col,n=nfft) for col in w]
    signs = np.where(omega%2==0,1,-1)
    delta_twice = np.zeros(x+1, np.int64)
    loss = 0.
    for d in range(1,dmax+1):
        f = np.zeros(2*x+1)
        f[d::d] = signs[d::d]
        trans = rfft(f,n=nfft)
        for g in transforms:
            arr = irfft(trans*g, n=nfft)[x:2*x+1]
            rounded = np.rint(arr)
            loss = max(loss,float(np.max(np.abs(arr-rounded))))
            delta_twice += np.abs(rounded).astype(np.int64)
    assert loss < 1.e-5
    imax = int(2*np.argmax(delta_twice[::2]))
    for i in set([imax,0,x//2,x]):
        assert direct_delta(x+i,dmax,w,omega)==delta_twice[i]
    rms = math.sqrt(sum(int(v)**2 for v in delta_twice)/(4*x))
    peak = int(delta_twice[imax])/2
    ratio = peak/rms
    return dict(X=x,D=dmax,ceil_z=z,ceil_y=y,peak_at=x+imax,
                max_even=peak,rms_all=rms,peak_over_rms=ratio,
                exponent=math.log(ratio,x),
                threshold_delta_one_eighth=x**.125,rounding_loss=loss)


def pointwise(N, x, w, omega, prime, z, y):
    # Check a stronger version of (18), charging the exact square and edge errors.
    n = np.arange(1,N)
    cop = np.gcd(n,N)==1
    odd = omega[n]%2==1
    admissible = cop & odd & prime[N-n]
    p = np.flatnonzero(prime[:y])
    rough = np.ones(N,dtype=bool)
    square = np.zeros(N,dtype=bool)
    k = np.zeros(N,dtype=np.int16)
    for q in p.tolist():
        if q<z:
            rough[q::q]=False
        else:
            k[q::q]+=1
    for q in np.flatnonzero(prime[:math.isqrt(N)+1]).tolist():
        square[q*q::q]=True
    A = admissible & rough[n]
    main = int((2-k[n[A]]).sum()) # twice the first two terms
    square_terms = n[A & square[n]]
    sq = int(len(square_terms))
    sq2 = int(np.maximum(2-k[square_terms],0).sum())
    # B-sieve threshold exactly X**(.249)
    cut = ceil_radical(x,249,1000)
    rough_b = np.ones(N,dtype=bool)
    for q in np.flatnonzero(prime[:cut]).tolist():
        rough_b[q::q]=False
    B = cop & odd & rough_b[n]
    switch2 = int(w[1][N-n[B]].sum())
    small = int(prime[:cut].sum())
    coarse4 = 2*main-switch2-4*sq-2*small
    rhs4 = 2*main-switch2-2*sq2-2*small
    pairs = int(np.count_nonzero(prime[n] & prime[N-n]))
    assert rhs4<=4*pairs
    return dict(N=N,R=pairs,first_two=main/2,B_sift=switch2/2,
                square_count=sq,square_cost=sq2/2,small_charged=small,
                coarse_lower=coarse4/4,lower=rhs4/4)


def tests(N):
    x = 2**(N.bit_length()-1)
    prime,omega=factor_tables(2*x)
    _,z,y,w=weights(x,prime)
    return pointwise(N,x,w,omega,prime,z,y)


if __name__ == '__main__':
    result=dict(constants=constants(),intervals=[interval(2**i) for i in range(10,18)],
                pointwise=[tests(n) for n in (10000,50000,100000,200048,400024,1000000)])
    print(json.dumps(result,indent=2))
