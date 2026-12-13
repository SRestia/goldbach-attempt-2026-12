"""Independent finite identities only. Standard library, no I/O except stdout."""
from collections import defaultdict
from fractions import Fraction as F
from itertools import product, combinations
from math import gcd, prod


def line(w, p):
    x, y = w
    return p if x % p == 0 else y * pow(x, -1, p) % p


def check_graph(primes, t, J, radius):
    # Each band has 3 primes. Signed symmetric test kernels in place of G3.
    bands = [primes[3*i:3*i+3] for i in range(t)]
    choices = list(product(*[list(combinations(b, J+1)) for b in bands]))
    labels = [tuple(sorted(sum(cc, ()))) for cc in choices]
    points = [(x, y) for x in range(1, radius+1) for y in range(-radius,radius+1)
              if gcd(x,y) == 1]
    root = (1, 0)
    edges = defaultdict(list)
    states = list(product(points, labels))
    for w,c in states:
        for v,z in states:
            a = tuple(p for p in z if p not in c)
            b = tuple(p for p in c if p not in z)
            if not all(len(set(a) & set(band)) == 1 for band in bands):
                continue
            d = prod(p for p in c if p in z)
            det = w[0]*v[1]-w[1]*v[0]
            if det % d:
                continue
            h = det//d+prod(b)-prod(a)
            weight = 3 if h == 0 else (1 if abs(h)%3 else -2)
            edges[w,c].append((v,z,a,b,weight))

    # Evaluate the direct integral over the actual line configurations,
    # keeping each line fixed throughout a whole path. Overall kappa is omitted.
    def delta(c):
        return F(1,prod(p+1 for p in c))

    steps = 3
    exact = [0]*steps
    for config in product(*(range(p+1) for p in primes)):
        ls = dict(zip(primes,config))
        sub = [(w,c) for w,c in states if all(line(w,p)==ls[p] for p in c)]
        f = {(w,c): int(w == root) for w,c in sub}
        for j in range(steps):
            f = {(w,c): sum(h*f.get((v,z),0) for v,z,a,b,h in edges[w,c])
                 for w,c in sub}
            exact[j] += sum(i*i for i in f.values())
    exact = [e*delta(primes) for e in exact]

    # G8-G12, apply E then project to coordinatewise mean zero.
    def subsets(seq):
        for k in range(len(seq)+1):
            yield from combinations(seq,k)

    def apply(f, reset):
        out = defaultdict(lambda: defaultdict(F))
        for w,c in states:
            for v,z,a,b,h in edges[w,c]:
                for u, arr in f[v,z].items():
                    keep = tuple(p for p in u if p not in b)
                    for ls, val in arr.items():
                        if not val:
                            continue
                        old = dict(zip(u,ls))
                        if any(p in old and old[p]!=line(w,p) for p in b):
                            continue
                        for ia in ([()] if reset else subsets(a)):
                            new = tuple(sorted(keep+ia))
                            ell = tuple(line(v,p) if p in ia else old[p] for p in new)
                            out[w,c,new][ell] += h*val*delta(set(a)-set(ia))
        ans = defaultdict(dict)
        for (w,c,u), arr in out.items():
            for i,p in enumerate(u):
                sums = defaultdict(F)
                for ls,val in arr.items():
                    sums[ls[:i]+ls[i+1:]] += val
                for other,s in sums.items():
                    for r in range(p+1):
                        arr[other[:i]+(r,)+other[i:]] -= s/(p+1)
            ans[w,c][u] = arr
        return ans

    def norms(reset):
        f = defaultdict(dict)
        for c in labels:
            f[root,c][()] = {():F(1)}
        ret = []
        for _ in range(steps):
            f = apply(f, reset)
            ret.append(sum(delta(c)*delta(u)*sum(x*x for x in arr.values())
                           for (w,c),cols in f.items() for u,arr in cols.items()))
        return ret

    expanded, reset = norms(False), norms(True)
    assert exact == expanded and exact != reset
    print("t,J,configs,states",t,J,1/delta(primes),len(states))
    print("direct = projected",*exact,"fresh-line model",*reset)


def check_common():
    # Count shared and coprime marked pairs separately. Verify (155)
    # by two evaluations at phase zero and verify the mixed signs in (157).
    pairs = 0
    stats = [0,0,0,0]
    for N in (1024,1458,2310,4096,4900):
        marks = [p for p in (3,5,7,11,13) if gcd(p,N)==1]
        triples = [(a,m,n) for a in marks for m in (17,19,23,29,31,37)
                   for n in range(9,48) if m*n<N and gcd(m*n,N)==1]
        def alpha(m):
            return complex(m%5-2, m%7-3)
        def gamma(n):
            return complex(n%3-1,n%4-2)
        agg = defaultdict(complex)
        actual = defaultdict(complex)
        for a,m,n in triples:
            agg[a*m*n%N] += alpha(m)*gamma(n)
            if (N-m*n)%a==0:
                actual[(N-m*n)//a] += alpha(m)*gamma(n)
        e = eq = 0j
        for a,m,n in triples:
            for b,r,s in triples:
                pairs += 1
                u = b*m*n-a*r*s
                if u%N:
                    continue
                val = alpha(m)*gamma(n)*(alpha(r)*gamma(s)).conjugate()
                e += val
                same = (N-m*n)%a==0 and (N-r*s)%b==0 and u==N*(b-a)
                if a!=b:
                    assert same == (u==N*(b-a))
                elif u==0 and not same:
                    stats[0] += 1
                if same:
                    eq += val
                    stats[1+(a!=b)] += 1
                if a!=b and s%b and n%a:
                    assert u != 0
                    assert gcd(b*m,s)==gcd(a*r,n)==1
                    left = alpha(m).conjugate()*gamma(s)
                    right = alpha(r).conjugate()*gamma(n)
                    assert left.conjugate()*right==val
                    stats[3] += 1
        def energy(d):
            return sum(z*z.conjugate() for z in d.values())
        assert e==energy(agg) and eq==energy(actual)
    assert all(stats)
    print("pairs, spurious shared, true diagonal marks, coprime solutions, minor candidates",pairs,*stats)


if __name__ == "__main__":
    check_common()
    check_graph((2,3,5),1,1,4)
    check_graph((2,3,5,7,11,13),2,0,1)
