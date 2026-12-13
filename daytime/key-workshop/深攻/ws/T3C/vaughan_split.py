"""T3C numeric checks.
(1) Vaughan split (prime side m) of  S[F] = sum_{m<N/2} Lambda(m) F(m),  F(m)=mu(N-m)*R_z(N-m)
    for true mu and for a Goldbach-killing r-side fake nu (compensated flip).
(2) Reflected Chen statistic X(A) = sum_{p1~A, p2>U} log p2 * F(p1 p2).
(3) Centered-dilation Mobius pair correlations K_{aa'} = sum_b F(ab)F(a'b), vs random-sign surrogate.
Usage: python -I vaughan_split.py N
"""
import sys, math, time
import numpy as np

t0 = time.time()
N = int(sys.argv[1]) if len(sys.argv) > 1 else 20_000_000
rng = np.random.default_rng(12345)
L = math.log(N)
z = math.exp(0.35 * L ** 0.8)
U = V = int(round(N ** (1 / 3)))
H = N // 2  # m in [1, H)

# smallest prime factor sieve up to N
spf = np.zeros(N + 1, dtype=np.int32)
for p in range(2, int(N ** 0.5) + 1):
    if spf[p] == 0:
        idx = np.arange(p * p, N + 1, p)
        sel = spf[idx] == 0
        spf[idx[sel]] = p
isprime = (spf == 0)
isprime[:2] = False
spf[isprime] = np.arange(N + 1, dtype=np.int32)[isprime]

# Mobius up to N
mu = np.ones(N + 1, dtype=np.int8)
mu[0] = 0
primes_small = np.nonzero(isprime[: int(N ** 0.5) + 1])[0]
for p in np.nonzero(isprime)[0]:
    mu[p::p] *= -1
    pp = p * p
    if pp <= N:
        mu[pp::pp] = 0
print(f"N={N} L={L:.3f} z={z:.2f} U=V={U}  sieve {time.time()-t0:.1f}s", flush=True)

# Lambda up to N (prime powers)
Lam = np.zeros(N + 1, dtype=np.float64)
for p in np.nonzero(isprime)[0]:
    lp = math.log(p)
    q = int(p)
    while q <= N:
        Lam[q] = lp
        if q > N // p:
            break
        q *= p

m = np.arange(H)  # m index 0..H-1, use m>=1
r = N - m
R = (spf[r] > z) & (r > 1)
F_mu = np.where(R, mu[r], 0).astype(np.float64)
F_mu[0] = 0.0

# Goldbach partners: r in (N/2,N) prime, N-r prime  <=> m prime, r prime
GP_m = np.nonzero(isprime[m] & isprime[r] & (m >= 1))[0]
# compensation set: r prime, N-r = m composite with spf(m) > U (U-rough composite)
cand = np.nonzero(isprime[r] & (~isprime[m]) & (m > 1) & (spf[m] > U))[0]
G_log = 2 * np.sum(np.log(GP_m))
c = G_log / np.sum(np.log(cand))
print(f"|GP|={len(GP_m)} |cand|={len(cand)} comp weight c={c:.3f}", flush=True)
F_nu = F_mu.copy()
F_nu[GP_m] += 2.0          # mu(r)=-1 -> +1 on Goldbach-partner primes r
F_nu[cand] -= c            # compensation on primes r with N-r U-rough composite

# random-sign surrogate on same support
F_rnd = np.where(F_mu != 0, rng.choice([-1.0, 1.0], size=H), 0.0)

mu_le_U = mu[: U + 1].astype(np.float64)
logk = np.zeros(H); logk[1:] = np.log(np.arange(1, H))

# g = mu_{<=U} * Lambda_{<=V}, supported on q <= U*V
Q = min(U * V, H - 1)
g = np.zeros(Q + 1)
for d in range(1, U + 1):
    if mu[d] == 0:
        continue
    for e in range(2, min(V, Q // d) + 1):
        if Lam[e]:
            g[d * e] += mu[d] * Lam[e]
gq = np.nonzero(g)[0]

# c(k) = sum_{d|k, d>U} mu(d) = -sum_{d|k,d<=U} mu(d) for k>1
Kmax = H // (V + 1) + 1
ck = np.zeros(Kmax + 1)
for d in range(1, U + 1):
    if mu[d]:
        ck[d::d] -= mu[d]
ck[1] = 0.0

def split(F):
    tot = float(np.dot(Lam[:H], F))
    small = float(np.dot(Lam[: V + 1], F[: V + 1]))  # Lambda_{<=V} part
    I1 = 0.0
    for d in range(1, U + 1):
        if mu[d]:
            k = np.arange(1, (H - 1) // d + 1)
            I1 += mu[d] * float(np.dot(np.log(k), F[d * k]))
    I2 = 0.0
    for q in gq:
        I2 += g[q] * float(F[q:H:q].sum())
    II = 0.0
    for k in range(U + 1, Kmax + 1):
        if ck[k] == 0:
            continue
        emax = (H - 1) // k
        if emax <= V:
            break
        e = np.arange(V + 1, emax + 1)
        II += ck[k] * float(np.dot(Lam[e], F[e * k]))
    return dict(total=tot, LamV=small, I1=I1, minusI2=-I2, II=II,
                check=small + I1 - I2 + II - tot)

out = {}
for name, F in (("mu", F_mu), ("nu_fake", F_nu), ("random", F_rnd)):
    t1 = time.time()
    out[name] = split(F)
    print(name, {k: round(v, 1) for k, v in out[name].items()}, f"{time.time()-t1:.1f}s", flush=True)
print(f"Goldbach weight 2*sum_GP log m = {G_log:.1f}")
print(f"sqrt(sum Lam^2 F^2) (random scale) = {math.sqrt(float(np.dot(Lam[:H]**2, F_mu**2))):.1f}")

# (2) reflected Chen statistic per dyadic A for p1 in [A,2A), p2 > U prime, p1 p2 < H
print("\n(2) X(A) = sum_{p1~A,p2>U} log p2 F(p1p2) ; z-score vs sqrt(sum (log p2)^2 F^2)")
plist = np.nonzero(isprime[:H])[0]
A = U + 1
while A < H // (U + 1):
    tot = {"mu": 0.0, "nu_fake": 0.0, "random": 0.0}; ss = 0.0
    for p1 in plist[(plist >= A) & (plist < 2 * A)]:
        p2 = plist[(plist > U) & (plist < (H - 1) // p1 + 1)]
        p2 = p2[p2 * p1 < H]
        if len(p2) == 0:
            continue
        idx = p1 * p2; w = np.log(p2)
        tot["mu"] += float(np.dot(w, F_mu[idx]))
        tot["nu_fake"] += float(np.dot(w, F_nu[idx]))
        tot["random"] += float(np.dot(w, F_rnd[idx]))
        ss += float(np.dot(w * w, F_mu[idx] ** 2))
    sd = math.sqrt(ss) if ss else 1.0
    print(f"A={A:8d}  mu z={tot['mu']/sd:+7.2f}  nu z={tot['nu_fake']/sd:+9.2f}  rnd z={tot['random']/sd:+7.2f}  sd={sd:.0f}", flush=True)
    A *= 2

# (3) centered-dilation correlations
print("\n(3) K_{aa'} = sum_b F(ab)F(a'b), a,a' in [A,2A), ab<N/2; z = K/sqrt(n)")
for A in (64, 300, 2000):
    B = (H - 1) // (2 * A)
    a = np.arange(A, 2 * A)
    b = np.arange(1, B + 1)
    idx = np.outer(a, b)
    for name, F in (("mu", F_mu), ("nu_fake", F_nu), ("random", F_rnd)):
        Mx = F[idx]
        K = Mx @ Mx.T
        S = (Mx != 0).astype(np.float64)
        n = S @ S.T
        off = (~np.eye(A, dtype=bool)) & (n > 0)
        zz = K[off] / np.sqrt(np.maximum(n[off], 1))
        s1 = np.linalg.norm(Mx, 2)
        print(f"A={A:5d} B={B:7d} {name:8s} valid-pair z: mean={zz.mean():+.3f} rms={np.sqrt((zz**2).mean()):.3f} "
              f"max|z|={np.abs(zz).max():.2f} sigma1/sqrt(B)={s1/math.sqrt(B):.2f} "
              f"rowsum|K|/(A sqrt(n)) ={np.mean(np.abs(K[off])/np.sqrt(np.maximum(n[off],1))):.3f}", flush=True)
print(f"done {time.time()-t0:.1f}s")
