"""CKDY0: exact (not Monte Carlo) check of DY0 model combinatorics.
E over eps of the a-dependent parts of Y_c, Z, and pair counts R(t)."""
import os, sys
os.environ["OMP_NUM_THREADS"] = "1"
from math import log
from collections import defaultdict

def sieve(n):
    sp = list(range(n+1))
    for i in range(2, int(n**.5)+1):
        if sp[i] == i:
            for j in range(i*i, n+1, i):
                if sp[j] == j: sp[j] = i
    return sp

def factor(n, sp):
    f = []
    while n > 1:
        p = sp[n]; f.append(p); n //= p
    return f

def mu(n, sp):
    f = factor(n, sp)
    return 0 if len(set(f)) < len(f) else (-1)**len(f)

def run(N, ks):
    x = N/1.1
    sp = sieve(2*N)
    isp = lambda n: n > 1 and sp[n] == n
    small = max(ks)
    # edges
    star = {}   # vertex -> (center q, role, k)
    edges = []
    for k in ks:
        for q in range(int(.65*x/k)+1, int(.70*x/k)+1):
            if not isp(q) or not (.65*x < k*q < .70*x): continue
            p = N - k*q
            if isp(p) and .40*x < p < .45*x:
                edges.append((p, q, k))
    leaves = [e[0] for e in edges]
    assert len(leaves) == len(set(leaves)), "a leaf has two edges"
    centers = set(e[1] for e in edges)
    assert not (centers & set(leaves))
    for p, q, k in edges: star[p] = (q, 'leaf')
    for q in centers: star[q] = (q, 'center')
    assert all(N % v for v in star), "vertex divides N"
    def coef(v, a):  # chi(v) = coef * eps_q
        return 0.5 if star[v][1] == 'center' else a
    def chi_struct(n, a):
        """return (star id, coef) if chi(n) = coef*eps_star, ('det',val) if deterministic, None if 0"""
        vs = []; c = 1.0
        for p in factor(n, sp):
            if p <= small: continue
            if p in star: vs.append(p); c *= coef(p, a)
            else: return None
        if not vs: return ('det', c)
        if len(vs) > 1:
            raise RuntimeError("two vertices in one number")
        return (star[vs[0]][0], c)
    res = {}
    S_Y = sum(log(p) for p, q, k in edges)
    S_Z = sum(log(p)*log(q) for p, q, k in edges)
    for a in (-0.5, 0.0, 0.5):
        # E[Y_c]-Y: sum over m<N/2 vertex, r=N-m: -w(m)*E[chi(m)chi(r)]*(mu^2-mu)(r)
        dY = 0.0
        for m in star:
            if m >= N/2: continue
            r = N - m
            mr = mu(r, sp)
            if mr != -1: continue
            s = chi_struct(r, a)
            if s and s[0] == star[m][0]:
                dY += -log(m) * coef(m, a) * s[1] * 2
        # E[Z]-Z cross terms: d+e=N, d = s*u (u vertex), e = t*v (v vertex same star)
        dZ = 0.0
        X = N; R = X**.499; D = X**.502
        inbox = lambda d, e: (d > D and e > R) or (R < d <= D and e > D)
        for u in star:
            for s in range(1, N//u + 1):
                d = s*u; e = N - d
                if e <= 0 or not inbox(d, e): continue
                for v in set(factor(e, sp)):
                    if v in star and star[v][0] == star[u][0]:
                        dZ += mu(s, sp)*mu(e//v, sp)*log(u)*log(v)*coef(u, a)*coef(v, a)
        res[a] = (dY, dZ)
    # pair counts: for each even t <= 2x, number of ordered same-star vertex pairs (u,v), u+v=t
    cnt = defaultdict(int)
    bystar = defaultdict(list)
    for v, (q, role) in star.items(): bystar[q].append(v)
    for q, vs in bystar.items():
        for u in vs:
            for v in vs:
                if u != v: cnt[u+v] += 1
    print(f"N={N} ks={ks} edges J={len(edges)} stars={len(centers)}")
    print(f"  S_Y=sum log p={S_Y:.2f}  S_Z=sum logp logq={S_Z:.2f}")
    for a in res:
        print(f"  a={a:+.1f}: E[Y_c]-Y={res[a][0]:.4f} (pred {-a*S_Y:.4f})  E[Z]-Z={res[a][1]:.4f} (pred {a*S_Z:.4f})")
    print(f"  N in pair-shift table: {cnt.get(N,0)}; max ordered same-star pairs at one t: {max(cnt.values()) if cnt else 0}")

if __name__ == '__main__':
    run(2_000_002, [15, 21, 33, 39, 51, 57])
    run(4_000_000, [15, 21, 33, 39, 51, 57, 69, 87])
