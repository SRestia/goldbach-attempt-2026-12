# 核 HA2 ④ 与 HA1：影子首块 sum a_r mu(r) 与预测 (N/2)V_N(z)；z=exp(sqrt L)
import sys, math, numpy as np
def sieve(n):
    lpf = np.zeros(n+1, dtype=np.int64)
    for p in range(2, int(n**0.5)+1):
        if lpf[p]==0:
            blk = lpf[p*p::p]; blk[blk==0] = p
    idx = np.nonzero(lpf==0)[0]; lpf[idx] = idx  # primes (and 0,1)
    lpf[1] = n+10
    mu = np.ones(n+1, dtype=np.int64); mu[0]=0
    primes = np.nonzero(lpf[2:]==np.arange(2,n+1))[0]+2
    for p in primes:
        mu[p::p] *= -1
        if p*p<=n: mu[p*p::p*p] = 0
    return lpf, mu, primes
Ns = [int(a) for a in sys.argv[1:]]
nmax = max(Ns)
lpf, mu, primes = sieve(nmax)
isP = np.zeros(nmax+1, bool); isP[primes]=True
for N in Ns:
    L = math.log(N); z = math.exp(math.sqrt(L))
    ps = primes[primes<=z]
    V = np.prod(1-1/ps)
    VN = np.prod([1-1/(l-1) for l in ps if N % l])
    S = 2*np.prod([1-1/(l-1)**2 for l in primes[(primes>2)&(primes<10**6)]])*np.prod([(l-1)/(l-2) for l in primes[(primes>2)&(primes<10**6)] if N%l==0])
    M = S*N/(2*L)
    r = np.arange(N//2+1, N)          # complement r in (N/2,N), source m=N-r < N/2
    m = N - r
    Rm = lpf[m] > z; Rr = lpf[r] > z
    b = Rm / V
    a = b*(1 + mu[r]*Rr)
    Sa = float(np.sum(a*mu[r])); Sb = float(np.sum(b*mu[r])); S2 = float(np.sum(b*mu[r]**2*Rr))
    zeroP = float(np.sum(a*isP[r]))
    w = np.where(isP[m], np.log(np.maximum(m,2)), 0.0)
    Y = float(np.sum(w*mu[r]))
    Bz = float(np.sum(w*mu[r]**2*Rr))
    print(f"N={N} z={z:.1f} M={M:.4g} | Sa/M={Sa/M:.3f} Sb/M={Sb/M:.3f} S2/M={S2/M:.3f} pred (N/2)VN/M={(N/2)*VN/M:.3f} asym e^-g sqrtL={math.exp(-0.5772156649)*math.sqrt(L):.3f} | a on prime r={zeroP:.1f} | true Y/M={Y/M:.4f} B_z/M={Bz/M:.3f}")
