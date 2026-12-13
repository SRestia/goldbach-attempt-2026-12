"""K19 full-circle phase-moment check. Random pair signs, not a discrepancy certificate."""
import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
import numpy as np


def run(k, oversample):
    n = 1 << k
    m = n * oversample
    L = np.log(n)
    is_p = np.ones(n + 1, dtype=bool)
    is_p[:2] = False
    for j in range(2, int(n**0.5) + 1):
        if is_p[j]:
            is_p[j*j::j] = False
    w = np.zeros(n + 1)
    w[is_p] = np.log(np.flatnonzero(is_p))
    lo = np.flatnonzero((is_p & is_p[::-1])[:n//2])
    hi = n - lo
    r = 2 * (w[lo] @ w[hi])
    signs = np.random.Generator(np.random.PCG64(1900 + k)).choice([-1, 1], lo.size)
    # Negative Fourier convention in rfft. The real part is unchanged by conjugation.
    phase = np.exp(2j * np.pi * np.arange(oversample) / oversample)
    b = [0., 1/L, 2/L, 4/L, 1.]
    def moment(v):
        z = np.fft.rfft(v, n=m)
        scale = np.abs(z) / n
        z *= z
        for j, factor in enumerate(phase):
            z[j::oversample] *= factor
        a = z.real.copy()
        del z
        a[[0, -1]] *= .5
        return np.array([2 * (a @ np.power(scale, t)) / m for t in b])
    p = moment(w)
    assert abs(p[0] / r - 1) < 1e-10
    rows = []
    for delta in [-1, 1]:
        v = w.copy()
        v[lo] *= 1 + signs
        v[hi] *= 1 + delta * signs
        t = moment(v)
        assert abs(t[0] - v @ v[::-1]) < r * 1e-10
        if delta < 0:
            assert not np.any(v * v[::-1])
        rows.append(t)
    print(k, oversample, "R/n %.6f" % (r / n), "T-/R %.6f T+/R %.6f" %
          (rows[0][0] / r, rows[1][0] / r),
          "gap/(2R)", np.round((rows[1] - rows[0]) / (2*r), 6),
          "(P-T-)/R", np.round((p - rows[0]) / r, 6), flush=True)


if __name__ == "__main__":
    for exponent in [16, 18, 20, 21]:
        for factor in [4, 8]:
            run(exponent, factor)
