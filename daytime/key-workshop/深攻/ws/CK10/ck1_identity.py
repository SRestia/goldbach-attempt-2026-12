"""CK10 item 1: verify 1_P(r) = (1-mu(r)) H(r) + G(r) for all squarefree 2<=r<=R,
with H, G computed independently by full divisor enumeration (all d|r, no cutoff).
Item 2 sanity: for a few N, O, D, E, R_half, M and the exact decomposition."""
import os, sys
os.environ["OMP_NUM_THREADS"] = "1"
import numpy as np
from math import log, isqrt

R = int(sys.argv[1]) if len(sys.argv) > 1 else 10**6

def sieve(n):
    pr = np.ones(n+1, bool); pr[:2] = False
    for p in range(2, isqrt(n)+1):
        if pr[p]: pr[p*p::p] = False
    ps = np.flatnonzero(pr)
    mu = np.ones(n+1, np.int64); mu[0] = 0
    for p in ps:
        mu[p::p] *= -1
        if p*p <= n: mu[p*p::p*p] = 0
    return pr, ps, mu

def rho(s):
    out = np.zeros_like(s)
    out[s >= 1] = 1.0
    m = (s > 0) & (s < 1)
    u = s[m]
    out[m] = 1.0/(1.0+np.exp(np.clip(1/u - 1/(1-u), -700, 700)))
    return out

def f(x, h):
    return (0.5-x)*rho((0.5-x)/h - 1)

def g(x, h):
    return 0.5 - x - f(x, h) + f(1-x, h)

pr, ps, mu = sieve(R)
# all pairs (d, r), d|r, r squarefree, r>=2
D_list, R_list = [], []
for d in range(1, R+1):
    if mu[d] == 0: continue
    r = d*np.arange(1, R//d+1, dtype=np.int64)
    r = r[(mu[r] != 0) & (r >= 2)]
    D_list.append(np.full(len(r), d, np.int64)); R_list.append(r)
dd = np.concatenate(D_list); rr = np.concatenate(R_list)
del D_list, R_list
x = np.log(dd)/np.log(rr)
mud = mu[dd].astype(float)
print("pairs", len(dd), "squarefree r>=2:", int(np.sum(mu[2:] != 0)))

# sanity on profile: g odd about 1/2, supported in |x-1/2|<2h, |g|<=2h
xs = np.linspace(0, 1, 200001)
for h in (1/16, 1/32, 0.01, 0.2, 0.3):
    gv = g(xs, h)
    odd = np.max(np.abs(gv + g(1-xs, h)))
    supp = np.max(np.abs(gv[np.abs(xs-0.5) > 2*h + 1e-12])) if np.any(np.abs(xs-0.5) > 2*h+1e-12) else 0.0
    print(f"h={h:.4f}  max|g(x)+g(1-x)|={odd:.2e}  max|g| off band={supp:.2e}  max|g|/h={np.max(np.abs(gv))/h:.3f}")

res = {}
for h in (1/16, 1/32, 0.01, 0.2, 0.3):
    H = np.bincount(rr, weights=mud*f(x, h), minlength=R+1)
    G = np.bincount(rr, weights=mud*g(x, h), minlength=R+1)
    sf = np.flatnonzero(mu != 0); sf = sf[sf >= 2]
    lhs = pr[sf].astype(float)
    rhs = (1 - mu[sf])*H[sf] + G[sf]
    err = np.max(np.abs(lhs - rhs))
    Gmu1 = np.max(np.abs(G[sf][mu[sf] == 1]))
    # cases
    cases = {"prime": pr[sf], "mu=+1 (even omega)": mu[sf] == 1,
             "mu=-1 composite (odd omega>=3)": (mu[sf] == -1) & ~pr[sf]}
    s = "  ".join(f"{k}: n={int(c.sum())} maxerr={np.max(np.abs(lhs[c]-rhs[c])):.1e}" for k, c in cases.items())
    print(f"h={h:.4f} identity max err over {len(sf)} squarefree r: {err:.2e}; max|G| on mu=1: {Gmu1:.1e}")
    print("   ", s)
    res[h] = (H, G)

# r=1 convention: x_1 := 0 -> H(1)=f(0)=1/2, G(1)=g(0)
for h in (1/16, 1/32):
    print("r=1 with x_1:=0: (1-mu)H+G =", 0*0.5 + float(g(np.array([0.0]), h)[0]), "(LHS 0)")

# ---- item 2 sanity: exact decomposition of R_half for a few N
def singular(N):
    s = 2.0
    for p in ps[1:]:
        if p > 10**6: break
        s *= (1 - 1/(p-1)**2)
    for p in ps[1:]:
        if N % p == 0: s *= (p-1)/(p-2)
    return s

for N in (999998, 1000000, 510510):
    if N > R: continue
    for h in (1/16, 1/32):
        H, G = res[h]
        m = ps[(2*ps < N)]
        r = N - m
        w = np.log(m)
        mu2 = (mu[r] != 0).astype(float)
        O = np.sum(w*mu2*H[r])
        twist_total = np.sum(w*mu[r]*H[r])
        # blocks by dyadic d, d <= N^{1/2-h}
        blocks = {}
        for d in range(1, int(N**(0.5-h))+1):
            if mu[d] == 0: continue
            idx = np.flatnonzero(r % d == 0)
            if len(idx) == 0: continue
            val = np.sum(w[idx]*mu[r[idx]]*mu[d]*f(np.log(d)/np.log(r[idx]), h))
            j = d.bit_length()-1
            blocks[j] = blocks.get(j, 0.0) + val
        Dabs = sum(abs(v) for v in blocks.values())
        Esgn = np.sum(w*mu2*G[r]); Eabs = np.sum(w*mu2*np.abs(G[r]))
        Rh = np.sum(w*pr[r])
        M = singular(N)*N/(2*log(N))
        print(f"N={N} h={h:.4f}  O/M={O/M:.4f}  Rhalf/M={Rh/M:.4f}  D/M={Dabs/M:.4f}  "
              f"E/M={Eabs/M:.4f}  check O-sum(S_j)+Esgn-Rhalf={O-sum(blocks.values())+Esgn-Rh:.2e}  "
              f"sumS_j-twist_total={sum(blocks.values())-twist_total:.2e}")
        # 1+lambda model: c=1+mu on squarefree r; nu_c = mu^2 -> D' >= O ; error = sum w (1+mu) mu^2 G
        print(f"    1+lambda model: error term sum w(1+mu)G = {np.sum(w*mu2*(1+mu[r])*G[r]):.2e}")
