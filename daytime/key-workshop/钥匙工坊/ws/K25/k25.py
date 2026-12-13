"""K25. Run with D:/anaconda/python.exe -B k25.py inside the workspace."""
import os
os.environ["OMP_NUM_THREADS"] = os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
import csv
import math
import numpy as np
from scipy.fft import rfft, irfft, next_fast_len


def parameters(n):
    d = round(n ** (1/3))
    while d**3 > n:
        d -= 1
    while (d+1)**3 <= n:
        d += 1
    return d, math.ceil(math.log(n))


def weights(n, rng):
    prime = np.ones(n+1, bool)
    prime[:2] = False
    for p in range(2, math.isqrt(n)+1):
        if prime[p]:
            prime[p*p::p] = False
    p = np.flatnonzero(prime)
    w = np.zeros(n+1)
    w[p] = np.log(p)
    half = rng.integers(0, 2, n+1, dtype=np.int8)
    u = half.copy()
    pairs = p[(p < n//2) & prime[n-p]]
    u[n-pairs] = 1-u[pairs]
    u[n//2] = 0
    assert not np.any((prime*u) & (prime*u)[::-1])
    return dict(P=w, U=2*w*u, B=2*w*half)


def masks(n, widths):
    # W_hat(k) for 0<=k<=n, disjoint rational windows on the circle.
    d, _ = parameters(n)
    mu, phi = np.ones(d+1, int), np.arange(d+1)
    for p in range(2, d+1):
        if phi[p] == p:
            phi[p::p] -= phi[p::p] // p
            mu[p::p] *= -1
            mu[p*p::p*p] = 0
    k = np.arange(n+1, dtype=float)
    model = np.zeros(n+1)
    wide = {a:np.zeros(n+1) for a in widths}
    for q in range(1, d+1):
        c = np.zeros(q)
        for f in range(1, q+1):
            if q % f == 0:
                c[::f] += f*mu[q//f]
        assert c[0] == phi[q]
        c = np.resize(c, n+1)
        model += c * (mu[q]/phi[q])
        for a in widths:
            assert 2*a*d*d < n
            radius = a*d/(q*n)
            wide[a][0] += 2*radius*phi[q]
            wide[a][1:] += c[1:]*np.sin((2*np.pi*radius)*k[1:])
    for v in wide.values():
        v[1:] /= np.pi*k[1:]
        v *= -1
        v[0] += 1
    return model, wide


def spectrum(w, masks):
    n = len(w)-1
    size = next_fast_len(2*n+1, real=True)
    z = rfft(w, size)
    r = irfft(z*z, size)[:2*n+1]
    auto = irfft(z.real**2+z.imag**2, size)[:n+1]
    assert abs(r[n] - np.dot(w,w[::-1])) < 1.e-6
    out = {}
    for a, v in masks.items():
        coeff = v[0]*r[n] + np.dot(v[1:],r[n+1:]+r[:n][::-1])
        mass = v[0]*auto[0] + 2*np.dot(v[1:],auto[1:])
        out[a] = (coeff/n, coeff/mass, mass/n)
    return r[n]/n, out


def test(g, factor):
    n = len(g)-1
    _, h = parameters(n)
    size = next_fast_len(factor*n+1, real=True)
    gg = irfft(rfft(g, size)**2, size)[:2*n+1]
    end = math.ceil(size/h)
    t = np.arange(end)/size
    full = rfft(gg**2, size)[:end].copy()
    cut = full.copy()
    for r in range(h+1):
        a = rfft(g[:n+1-r]*g[r:], size)[:end]
        cut -= (1 if r==0 else 2)*np.exp(-2j*np.pi*r*t)*a**2
    k = 2*h*(1-h*t)/size
    k[0] *= 0.5
    scale = n*n
    use = t >= n**(-0.75)
    T = np.dot(k[use], np.abs(cut[use]))/scale
    total = np.dot(k,np.abs(full))/scale
    assert total+1.e-7 >= (gg[n]/n)**2
    return T, total, gg[n]/n


def main():
    rng = np.random.default_rng(250031)
    with open("samples.csv","w",encoding="utf8",newline="") as f:
        writer = csv.writer(f)
        writer.writerow("power,n,model,B_over_D,R_n,d_n,rho,mass_n,T,total,G2_n,T_fine".split(","))
        for power in [16,18,20]:
            hi = 2**power
            for i in range(24):
                n = hi-(2*i)*(hi//(8*24))
                model, wide = masks(n, [2, 1] if i%6==0 else [2])
                for kind, w in weights(n, rng).items():
                    R, out = spectrum(w,wide)
                    val = [""]*4
                    if i%3==0:
                        val = [*test(w-model,4),test(w-model,8)[0] if i==0 else ""]
                    for a, data in out.items():
                        writer.writerow([power,n,kind,a,R,*data,*(val if a==2 else [""]*4)])
                f.flush()
                if i%6==0:
                    print(power,i,n,flush=True)

if __name__ == "__main__":
    main()
