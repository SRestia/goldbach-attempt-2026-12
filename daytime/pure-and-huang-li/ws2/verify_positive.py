"""Independent checks of the finite experiments. Run from ws2 with python -B.

This verifier does not import any of the search modules. It checks all graph
certificates, the saved least-factor counts and the explicitly bounded
subsets of the residue experiments listed at the end of this script.
"""
import json
from pathlib import Path
from math import comb,isqrt,log,gcd,prod,lcm
from fractions import Fraction as Q
from collections import Counter
from itertools import combinations
import numpy as np


def data(stem):
    return json.loads(Path(stem+'.json').read_text(encoding='ascii'))


def full_sieve(limit):
    prime=np.ones(limit+1,dtype=bool)
    prime[:2]=False
    for i in range(2,isqrt(limit)+1):
        if prime[i]:
            prime[i*i::i]=False
    return prime


def factors(m):
    f=[]
    i=2
    while i*i<=m:
        while m%i==0:
            m//=i
            f.append(i)
        i+=1 if i==2 else 2
    if m>1:
        f.append(m)
    return f


def graph_checks():
    pr=full_sieve(200000)
    for r in data('median_sample'):
        n,k,z=r['N'],r['k'],r['z']
        vs=[i for i in range(2,isqrt(n)+1) if pr[i] and 4*i*i>n and 16*i*i<=9*n]
        m=len(vs)
        assert m==r['M'] and k in [2,3]
        # Make adjacency bit sets with a product of small primes.
        modulus=prod(i for i in range(2,z+1) if pr[i])
        adj=[0]*m
        for i,a in enumerate(vs):
            for j in range(i):
                t=n-a*vs[j]
                if gcd(t,modulus)==1 and isqrt(t)**2!=t:
                    adj[i]|=1<<j
                    adj[j]|=1<<i
        deg=[a.bit_count() for a in adj]
        e=sum(deg)//2
        assert e==r['edges']
        hits=e
        if k==3:
            # A triangle contributes 3 pairs of edges and one triple.
            triangles=0
            for i,a in enumerate(adj):
                low=a&((1<<i)-1)
                while low:
                    j=low.bit_length()-1
                    low^=1<<j
                    triangles+=(low&adj[j]).bit_count()
            hits=e*(m-2)-sum(comb(d,2) for d in deg)+triangles
        assert hits==r['proper_hits'] and comb(m,k)==r['samples']
    for r in data('balanced_sample'):
        a=r['groups']; n=r['N']
        assert sorted(p for b in a for p in b)==np.flatnonzero(pr[:isqrt(n)+1]).tolist()
        assert all(len(b) in [r['h'],r['h']+1] for b in a)
        assert all(prod(c)>n for b in a for c in combinations(b,3))
        bds=[n-u*v for b in a for u,v in combinations(b,2)]
        assert len(bds)==r['block_products']
        assert all(any(z%d==0 for d in range(2,min(z,isqrt(isqrt(n))+1))) for z in bds)
    colors=data('color_certificate')
    pr=full_sieve(max(i['N'] for i in colors))
    for r in colors:
        n=r['N']
        vs=r['middle_primes']
        assert vs==[p for p in range(2,isqrt(n)+1) if pr[p] and p**3>n]
        for field in ['quadratic_labels','compressed_labels']:
            labels=r[field]
            bins={}
            for x,j in zip(vs,labels):
                bins.setdefault(j,[]).append(x)
            assert all(not pr[n-x*y] for group in bins.values() for x,y in combinations(group,2))
    print('All A, B graph certificates and C within-class prime checks passed.',flush=True)


def check_shells():
    # Odd indices j=0,1,... represent 2*j+1. All powers handled by spf.
    rows=data('rough_sample')
    top=max(r['N'] for r in rows)
    spf=np.zeros(top//2,dtype=np.uint16)
    sm=full_sieve(isqrt(top)+2)
    for r in range(isqrt(top),2,-1):
        if sm[r]:
            spf[r*r//2::r]=r
    spf[0]=1
    primes=np.flatnonzero(spf==0)*2+1
    for row in rows:
        n=row['N']
        common=primes[np.searchsorted(primes,isqrt(n),side='right'):np.searchsorted(primes,n-1)]
        f=spf[(n-common)//2]
        assert len(f)==row['prime_rows'] and np.count_nonzero(f==0)==row['pairs']
        if 'shells' not in row:
            continue
        cnt=np.bincount(f,minlength=isqrt(n)+1)
        # Scan forward from U toward the origin, independently of the search code.
        hi=row['umax']; z=[0.,0.,0.]
        for p in range(3,isqrt(n)+1,2):
            if not sm[p] or n%p==0:
                continue
            lo=hi*(p-2)/(p-1)
            for j,(u,v) in enumerate([(2.,5.),(5.,10.),(10.,row['umax'])]):
                z[j]+=int(cnt[p])*max(0.,min(v,hi)-max(u,lo))/(hi-lo)
            hi=lo
        assert abs(hi-2)<1.e-9
        assert max(abs(x-y) for x,y in zip(z,row['shells']))<1.e-4
    print('All 95 reflected rows and all recorded interval masses passed.',flush=True)


def jac(u,n):
    sign=1
    u%=n
    while u:
        while not u%2:
            u//=2
            if n%8 in [3,5]:
                sign=-sign
        n,u=u,n
        if n%4==u%4==3:
            sign=-sign
        u%=n
    return sign if n==1 else 0


def defect(m):
    fac=Counter(factors(m))
    if not fac or gcd(*fac.values())>1:
        return -1
    return (2**(len(fac)-1)-1)*prod((p-1)//2*p**(i-1) for p,i in fac.items())


def check_residues():
    for m in range(3,2048,2):
        if defect(m)>=0:
            residues={j*j%m for j in range(m)}
            b=sum(jac(j,m)==1 and j not in residues for j in range(m))
            assert b==defect(m)
    for r in data('residue_sample'):
        n=r['N']
        for w in r['witnesses']:
            def ok(m):
                f=factors(m)
                return len(f)>=2 and len(f)==len(set(f)) and all(
                    len({jac(d,l) for d in f})==1 for l in w['moduli'])
            assert all(ok(m) for m in w['accepted_composites'])
            if n==262144:
                assert [m for m in range(3,n,2) if ok(m)]==w['accepted_composites']
    for r in data('jacobi_sample'):
        for a in r['table']:
            e=a['nonprime_example']
            assert e['x']+e['y']==r['N'] and defect(e['x'])==e['a'] and defect(e['y'])==e['b']
            assert e['a']+e['b']==e['multiple']*e['q']
            assert a['Q']<=e['q']<2*a['Q']
        if r['N']<=262144:
            n=r['N']
            a=[defect(x) for x in range(1,n,2)]
            pos={x+y for x,y in zip(a,reversed(a)) if min(x,y)>=0 and max(x,y)>0}
            assert len(pos)==r['positive_distinct']
            for k in r['table']:
                low=k['Q']
                hits={d//u for d in pos for u in range(1,d//low+1) if not d%u and d//u<2*low}
                assert len(hits)==k['positive_hits']
    print('D retained examples, E direct Jacobi and divisor tests passed.',flush=True)


def check_stability():
    for r in data('stability_sample'):
        hist={tuple(a):b for a,b in r['histogram']}
        assert sum(hist.values())==r['trial_count']
        for b in r['table']:
            assert b['total']==sum(v for k,v in hist.items() if max(k)>=b['t'])
        n=r['N']
        if n>65536:
            continue
        val=[defect(z) for z in range(1,n,2)]
        def kernel(a):
            return prod(k for k,v in Counter(factors(a)).items() if v%2) if a else 0
        single=set(); double=[]
        for a,b in zip(val[:n//4],reversed(val)):
            if min(a,b)<0 or a+b==0:
                continue
            u,v=kernel(a),kernel(b)
            if min(u,v)==0 or u==v:
                single.add(max(u,v))
            else:
                double.append((a,b))
        assert len(single)==r['one_label_count'] and len(double)==r['two_label_rows']
        for chain in r['first']:
            s=single.copy();d=double[:]
            for ell,s1,d1 in chain:
                s={k for k in s if jac(-k,ell)==1}
                # here every live value is below the auxiliary prime itself
                assert ell>n
                d=[(u,v) for u,v in d if jac(-u,ell)==jac(-v,ell)==1]
                assert len(s)==s1 and len(d)==d1
    print('F all histograms and first six small-center histories passed.',flush=True)


def groups(n):
    ok={}
    for v in range(3,n,2):
        f=factors(v)
        if len(set(f))==len(f):
            ok[v]=v if len(f)>1 else 0
    return [(x,n-x,sorted({a,ok[n-x]}-{0})) for x,a in ok.items() if x<=n-x and n-x in ok]


def check_signs():
    for r in data('signs_sample'):
        n=r['N']
        if n>65536:
            continue
        g=[b for _,_,b in groups(n) if b]
        assert sum(len(a)==1 for a in g)==r['one_label_rows']
        for w in r['samples']:
            for k,field in [(r['t'],'prefix'),(r['t']+1,'next')]:
                strings=[]
                for b in g:
                    s={tuple(jac(v,h) for h in w['moduli'][:k]) for v in b}
                    if len(s)==1 and 0 not in next(iter(s)):
                        strings.append((next(iter(s)),len(b)))
                assert [len({s for s,_ in strings}),sum(i==1 for _,i in strings),
                        sum(i==2 for _,i in strings)]==w[field]
    print('G sign strings directly enumerated at the two smallest centers.',flush=True)


def check_small_probabilities():
    # Distributions of actual mask intersections. No inclusion-exclusion.
    for a in data('branches_sample'):
        n=a['N']
        if n>72 and n not in (96,120):
            continue
        tags=[s for _,_,s in groups(n) if s]
        primes=full_sieve(2*n**3)
        hist=Counter()
        for l in np.flatnonzero(primes[n**3:]).tolist():
            l+=n**3
            signs=[{pow(v,(l-1)//2,l) for v in s} for s in tags]
            c=sum(1<<i for i,s in enumerate(signs) if s=={1})
            d=sum(1<<i for i,s in enumerate(signs) if s=={l-1})
            hist[c,d]+=1
            hist[d,c]+=1
        states={(1<<len(tags))-1:1}
        for step in range(a['t']):
            nxt=Counter()
            for key,k in states.items():
                for (pos,neg),v in hist.items():
                    if key&pos:
                        nxt[key&pos]+=k*v
            states=nxt
        p=u=0
        for key,k in states.items():
            for (c,d),v in hist.items():
                if key&c:
                    p+=k*v
                    if key&d:
                        u+=k*v
        assert p==a['p_num'] and u==a['u_num']
    for a in data('lcm_sample'):
        n=a['N']
        values=[]
        for x,y,b in groups(n):
            if b:
                values.append(lcm(*b))
        assert sorted(values)==[v[0] for v in a['records']]
        if n>72 and n not in (96,120):
            continue
        prime=full_sieve(2*n**3)
        counts=Counter()
        for l in np.flatnonzero(prime[n**3:]).tolist():
            l+=n**3
            key=sum(1<<i for i,d in enumerate(values) if pow(d,(l-1)//2,l)==1)
            counts[key]+=1
        m=len(values)
        for addone,field in [(False,'without_pairs'),(True,'actual')]:
            ones=both=0
            for bitset in range(1<<(m+addone)):
                weight=(n-1)**(m+addone-bitset.bit_count())
                for act,v in counts.items():
                    shared=bitset>>m
                    plus=bool(shared or bitset&act)
                    minus=bool(shared or bitset&((1<<m)-1-act))
                    ones+=(plus+minus)*v*weight
                    both+=(plus and minus)*v*weight
            den=n**(m+addone)*sum(counts.values())
            prob=Q(ones,2*den)
            cov=Q(both,den)-prob**2
            saved=a[field]['cov_exact']
            assert cov==Q(saved['num'],saved['den'])
    print('H direct intersection DP and I full subset enumeration through 72, plus 96 and 120, passed.',flush=True)


if __name__=='__main__':
    check_small_probabilities()
    check_signs()
    check_stability()
    check_residues()
    graph_checks()
    check_shells()

