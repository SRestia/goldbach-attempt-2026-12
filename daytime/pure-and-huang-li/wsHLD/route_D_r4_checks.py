"""路线 D 第四轮有限恒等式检查。全部数据只在内存中生成。
No asymptotic bound, primality hypothesis or GRH is tested here.
"""
from cmath import exp, pi
from collections import Counter
from fractions import Fraction as Fr
from itertools import combinations, product
from math import gcd, isqrt, lcm, log, prod
from functools import lru_cache


def phase(x):
    return exp(2j*pi*(x % 1))


@lru_cache(None)
def fac(n):
    assert n >= 1
    out = []
    p = 2
    while p*p <= n:
        if n % p == 0:
            k = 0
            while n % p == 0:
                n //= p
                k += 1
            out.append((p,k))
        p += 1
    if n > 1:
        out.append((n,1))
    return tuple(out)


def mu(n):
    a = fac(n)
    return (-1)**len(a) if all(k == 1 for p,k in a) else 0


@lru_cache(None)
def divs(n):
    vals = [1]
    for p,k in fac(n):
        vals = [a*p**j for j in range(k+1) for a in vals]
    return tuple(sorted(vals))


def prime(n):
    return fac(n) == ((n,1),)


def lam(n):
    return log(fac(n)[0][0]) if len(fac(n)) == 1 else 0.0


def close(x,y):
    assert abs(x-y) < 1.e-8*(1+abs(x)+abs(y)), (x,y)


def test_intervals():
    count = 0
    for K in [1,2,4,8,16,32,64]:
        P = 4*K
        # w sampled on its plateau, with arbitrary nonzero values on both sides.
        seq = {u:mu(u)*(gcd(u,77)==1)*(1 if K<=u<=2*K else 0.7)
               for u in range(K//2+1,3*K)}
        for a0 in [0,1,K//2,K,2*K]:
            for stop in (K,K+K//2,2*K):
                terms = {k:(k**2+3*k)%11-5 for k in range(K,stop)}
                a_list = list(range(1-2*K,2*K+1))
                assert len({a%P for a in a_list}) == P and a_list[-1]==2*K
                parts = [0j,0j]
                for a in a_list:
                    A = sum(z*phase(-a*u/P) for u,z in seq.items())
                    B = sum(z*phase(a*k/P) for k,z in terms.items())
                    parts[int(abs(a)>a0)] += A*B/P
                close(sum(parts),sum(seq[k]*z for k,z in terms.items()))
                count += 1
    print("145, half-open DFT and exact complement:",count)


def test_vaughan():
    checks = 0
    for U in (1,2,5,13,47):
        for n in range(U+1,1001):
            k1 = k2 = 0
            a = b = 0.
            for u in divs(n):
                if u<=U:
                    a += mu(u)*log(n//u)
                for v in divs(n//u):
                    if max(u,v)<=U:
                        k1 -= mu(u)*mu(v)
                        a -= mu(u)*lam(v)
                    if min(u,v)>U:
                        k2 += mu(u)*mu(v)
                        b += mu(u)*lam(v)
            assert mu(n) == k1+k2
            close(a+b,lam(n))
            checks += 1
    print("A2, two exact decompositions:",checks)


def test_marks():
    bands = [(2,3),(5,7),(11,13)]
    checks = 0
    for primeset in product(range(2),repeat=6):
        v = 17*prod(p for p,i in zip((2,3,5,7,11,13),primeset) if i)
        rhs = Fr(0)
        for a in map(prod,product(*bands)):
            if v%a==0:
                w = v//a
                rhs += Fr(-mu(w),prod(1+sum(w%p==0 for p in band) for band in bands))
        assert rhs == mu(v)*all(any(v%p==0 for p in band) for band in bands)
        checks += 1
    print("165, repeated choices of distinct marked primes:",checks)


def test_base():
    count = nonunit = 0
    for N in (24,30,49,60,84):
        one,two = set(),set()
        for x in range(2,32):
            for y in range(1,35):
                for nu in range(N):
                    if (y-nu*x)%N:
                        continue
                    z = (y-nu*x)//N
                    if gcd(z,x)>1:
                        continue
                    c = pow(z,-1,x)
                    w = (y*c-N)//x
                    assert x*w-y*c == -N and (w-nu*c)%N == 0
                    one.add((x,y,nu,c))
                    nonunit += gcd(x,N)>1
                for c in range(1,x):
                    if gcd(c,x)>1:
                        continue
                    z0 = pow(c,-1,x)
                    if (y-N*z0)%x:
                        continue
                    nu = (y-N*z0)//x % N
                    two.add((x,y,nu,c))
        assert one == two
        count += len(one)
    assert nonunit
    print("159-161, primitive states, of which x nonunit:",count,nonunit)


def test_line_projection():
    # One inactive prime p at a time. The exact evaluation kernel is
    # const + mean-zero. Re-entering a previously used prime keeps its line.
    trials = 0
    for p in (2,3,5,7):
        m = p+1
        delta = Fr(1,m)
        for old,new in product(range(m),repeat=2):
            E = [int(a==new) for a in range(m)]
            centered = [z-delta for z in E]
            assert sum(centered)==0
            both = delta*int(old==new)
            actual = sum(Fr(1,m)*(a==new)*(a==old) for a in range(m))
            orth = delta**2 + sum(delta*(int(a==old)-delta)*centered[a] for a in range(m))
            assert actual==both==orth
            trials += 1
    print("G6-G11, one-coordinate return probabilities:",trials)


def test_reflection(M):
    N = M*M
    I = range((3*M+3)//4,4*M//5+1)
    Q = {q for q in I if mu(q) and gcd(q,N)==1}
    cutoff = N-1
    F = Counter()
    prime_terms = Counter()
    correction = Counter()
    C = Counter()
    G = Counter()
    for d,l in product(I,repeat=2):
        v = N-d*l
        if not lam(l) or gcd(d*l,N)>1 or d*l>cutoff:
            continue
        G[v] += mu(d)*lam(l)
        for q in Q:
            if v%q:
                continue
            k = v//q
            if prime(l):
                C[q] += mu(d*l)*mu(v)*log(l)
            if gcd(k,q)>1:
                continue
            weight = mu(k)*mu(d)*lam(l)
            F[q] += weight
            if not prime(l) or d==l:
                correction[q] += weight
            else:
                prime_terms[q] += weight
    for q in Q:
        close(F[q],prime_terms[q]+correction[q])
        close(prime_terms[q],-mu(q)*C[q])
    G = {v:val for v,val in G.items() if val}
    f = {a:mu(a) for a in range((44*M+99)//100,59*M//100+1)
         if mu(a) and gcd(a,N)==1}
    low,high = 2*min(I)-1,2*max(I)+1
    real_sol = false_sol = other = 0
    psi = Counter()
    for a in f:
        inv = pow(a,-1,N)
        for v in G:
            if not low*a<=2*v<=high*a:
                continue
            W = 0.5 if 2*v in (low*a,high*a) else 1
            for b in f:
                w = b*v*inv % N
                if w not in G:
                    continue
                g = gcd(a,b)
                z = (b*v-a*w)//N
                assert N*z == b*v-a*w
                j = gcd(v,w)
                c = sum(mu(r)*mu(e)*mu(ep)
                    for r in range(1,isqrt(M)+1)
                    for e in divs(a) for ep in divs(b)
                    if j%(g*lcm(r*r,e,ep))==0)
                if z==0:
                    if j%g:
                        false_sol += 1
                    target = (v%a==0 and v//a in Q and gcd(v//a,a*b)==1)
                    assert c==int(target)
                    real_sol += target
                else:
                    other += 1
                psi[z] += f[a]*f[b]*G[v]*G[w]*W*c
    close(psi[0],sum(x*x for x in F.values()))
    B = 2*max(map(abs,psi),default=0)+1
    integral = sum(val*phase(z*i/B) for z,val in psi.items() for i in range(B))/B
    close(integral,psi[0])
    assert real_sol and false_sol and other
    print("149,174-175 M=%d, q count=%d, accepted=%d, fractional=%d, nonconstant=%d, energy=%.9f"
        % (M,len(Q),real_sol,false_sol,other,psi[0]))


def test_difference():
    # A small model of the Fourier identity for a cutoff on hit bands.
    size = 64
    bands = [(2,3),(5,),(7,)]
    v = [mu(i+1)*((3*i+5)%11-5) for i in range(size)]
    g = [((i*i+7)%13-6) for i in range(size)]
    def mask(n):
        return int(sum(any(n%p==0 for p in band) for band in bands)<2)
    primes = [2,3,5,7]
    def subsets(s):
        for j in range(len(s)+1):
            yield from combinations(s,j)
    ans = sum(x*y*mask(i-j) for i,x in enumerate(v) for j,y in enumerate(g))
    zero = Fr(0)
    nonzero = 0j
    for s in subsets(primes):
        c = prod(s)
        coeff = sum((-1)**(len(s)-len(t))*mask(prod(t)) for t in subsets(s))
        zero += Fr(coeff,c)
        for j in range(1,c):
            nonzero += (coeff/c*sum(x*phase(i*j/c) for i,x in enumerate(v))
                        *sum(y*phase(-i*j/c) for i,y in enumerate(g)))
    assert zero==Fr(sum(mask(n) for n in range(prod(primes))),prod(primes))
    close(ans,zero*sum(v)*sum(g)+nonzero)
    print("difference mask, density and signed double sum:",zero,ans)


def test_local_kernel():
    count = 0
    for p in (2,3,5,7,11):
        invq = pow(13,-1,p)
        N = 221
        pts = [(u,v,(N-u*v)*invq%p) for u,v in product(range(p),repeat=2)]
        for size in (1,2,3):
            for S in combinations((0,1,2),size):
                marginal = Counter(tuple(x[i] for i in S) for x in pts)
                mean = sum(Fr(m*m,p**4) for m in marginal.values())
                var = sum(Fr(m,p*p)*(Fr(m,p*p)-mean)**2 for m in marginal.values())
                assert max(marginal.values())<=2*p
                assert var<=Fr(4,p**3)
                assert abs(mean-Fr(1,p**size)) <= Fr(2,p*p)
                count += 1
    print("185, coordinate subsets over finite fields:",count)


def fft_positive(a):
    n = len(a)
    if n == 1:
        return a
    half = n//2
    e = fft_positive(a[::2])
    o = fft_positive(a[1::2])
    rot = [phase(j/n)*z for j,z in enumerate(o)]
    return [e[j]+rot[j] for j in range(half)]+[e[j]-rot[j] for j in range(half)]


def test_character_identity():
    N = 2**19
    M = N**0.5
    I = range(int(3*M/4)+1,int(4*M/5)+1)
    # U(2^19) is the direct product of <-1> and <5>.
    n = N//4
    powers = [1]
    for j in range(1,n):
        powers.append((5*powers[-1])%N)
    assert powers[-1]*5%N==1 and len(set(powers))==n
    assert all(j%4==1 for j in powers)
    for cut in (False,True):
        H = Counter()
        D = Counter()
        V = Counter()
        for d in I:
            if d%2:
                D[d]=mu(d)
                V[d]=lam(d)
        for q in I:
            if not (q%2 and mu(q)):
                continue
            beta = phase(q/37.)
            y = (N-1) if not cut else (N*(60+q%3))//100
            for k in range(int(44*M/100)+1,int(59*M/100)+1):
                if k%2 and gcd(q,k)==1 and q*k>=N-y:
                    H[q*k] += beta*mu(k)
        expected = sum(H[N-d*l]*D[d]*V[l] for d in D for l in V)
        direct = sum(H[d*l]*D[d]*V[l] for d in D for l in V)
        assert direct==0
        vals = []
        for sign in (1,-1):
            maps = [fft_positive([a[r]+sign*a[N-r] for r in powers]) for a in (H,D,V)]
            value = sum(x*(y*z).conjugate() for x,y,z in zip(*maps))/(2*n)
            vals.append(value)
        close(vals[0]+vals[1],direct)
        close(vals[0]-vals[1],expected)
        if not cut:
            assert abs(expected)>1
            previous = expected
        else:
            assert abs(expected)>1 and abs(previous-expected)>1
        print("191, all characters:",2*n,"moving cutoff:",cut,"absolute value:",round(abs(expected),9))


if __name__ == "__main__":
    test_local_kernel()
    test_character_identity()
    test_intervals()
    test_vaughan()
    test_marks()
    test_base()
    test_line_projection()
    for M in (1024,1306,1534,1822):
        test_reflection(M)
    test_difference()
    print("All finite identity checks passed.")

