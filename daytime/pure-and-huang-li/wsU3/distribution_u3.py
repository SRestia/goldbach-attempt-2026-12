"""Exact finite laws for the experiment. Load the companion file locally.

Run from wsU3 with D:/anaconda/python.exe -I -S -B distribution_u3.py.
Integer counts throughout. Decimal formatting is for the terminal only.
"""
from fractions import Fraction
from itertools import product
from math import floor, log2, sqrt
from runpy import run_path
from sys import argv

helpers = run_path('probe_u3.py')
globals().update({s: helpers[s] for s in ('Counter', 'ceil', 'log', 'factors',
                                          'simple_bit', 'primes_to')})


def batch_distribution(ms, ks, n):
    y = ceil(log(n))**6
    cols = Counter()
    for ell in primes_to(y - 1):
        mask = sum(1 << i for i, m in enumerate(ms) if simple_bit(m, ell))
        cols[mask] += y - ell
    full = (1 << len(ms))-1
    dist = {full: 1}
    for j in range(max(ks)):
        frozen = sum(1 << i for i, k in enumerate(ks) if j >= k)
        nxt = Counter()
        for a, x in dist.items():
            for b, v in cols.items():
                nxt[a & (b | frozen)] += x*v
        dist = nxt
    assert sum(dist.values()) == sum(cols.values())**max(ks)
    return dist


def tv(a, b, shift=0):
    total_a, total_b = sum(a.values()), sum(b.values())
    overlap = sum(min(cnt*total_b, b.get(v-shift, 0)*total_a)
                  for v, cnt in a.items())
    return Fraction(total_a*total_b-overlap, total_a*total_b)


def laws(ms, dist, aa, ff):
    # Within each radical group retain the signed dependence of every row.
    R = sum(a*f for a, f in zip(aa, ff))
    blocks = {}
    for j, m in enumerate(ms):
        blocks.setdefault(factors(m), []).append(j)
    trans = Counter()
    local = {r: Counter() for r in blocks}
    for mask, mass in dist.items():
        s = 0
        for r, indexes in blocks.items():
            xr = sum(aa[i] * (ff[i]+(1-ff[i])*((mask >> i) & 1))
                     for i in indexes)
            local[r][xr] += mass
            s += xr
        trans[s] += mass
    ref = {0: 1}
    for lr in local.values():
        innovation = Counter()
        for a, b, c in product(lr, repeat=3):
            h = a - sorted((a, b, c))[1]
            innovation[h] += lr[a]*lr[b]*lr[c]
        nxt = Counter()
        for a, mass in ref.items():
            for h, v in innovation.items():
                nxt[a+h] += mass*v
        ref = nxt
    assert sum(ref.values()) == sum(dist.values())**(3*len(blocks))
    return (R, tv(trans, ref), tv(trans, ref, R),
            Fraction(trans[0], sum(trans.values())),
            Fraction(ref.get(0, 0), sum(ref.values())))


def run(n, subset=None, uneven=False):
    known = set(primes_to(n-1))
    pool = sorted(known) if subset is None else subset
    assert set(pool) <= known
    ms = [n-p for p in pool if p > 2 and n-p != 1]
    k = floor(log2(len(pool)))
    ks = [k]*len(ms)
    if uneven:
        ks[0] -= 1
        ks[-1] += 1
    assert min(ks) >= max(1, floor(log2(len(pool))/sqrt(1+log(log(n)))))
    assert sum(2**(-v) for v in ks) + (len(pool)-len(ms))*2**(-k) <= 2
    dist = batch_distribution(ms, ks, n)
    ones = [1]*len(ms)
    f = [int(m in known) for m in ms]
    tests = [('true' if not subset else 'sub', ones, f)]
    if not subset:
        deleted = {max(n-m, m) for m in ms if m in known}
        tests.append(('delete', [int(n-m not in deleted) for m in ms],
                      [int(m in known and m not in deleted) for m in ms]))
        signed = list(f)
        idx = [i for i, z in enumerate(f) if not z]
        assert len(idx) >= sum(f)
        for i in idx[:sum(f)]:
            signed[i] = -1
        tests.append(('signed', ones, signed))
    for name, a, g in tests:
        R, *data = laws(ms, dist, a, g)
        if name != 'true':
            assert R == 0
        elif R:
            assert data[-2] == 0
        print(n, len(pool), k, int(uneven), name, R,
              *(f'{float(v):.9f}' for v in data), flush=True)


def medium(n, M, k, y, R, B, groups, hits, ells, cumul):
    # Exact single-probe numerator for each radical via weighted bit counts.
    ms, comp, deleted = groups
    total = cumul[-1]
    masks = [bytearray((len(ells)+7)//8) for _ in range(y.bit_length())]
    for i, ell in enumerate(ells):
        u = y-ell
        for j, mask in enumerate(masks):
            if (u >> j) & 1:
                mask[i//8] |= 1 << (i % 8)
    masks = [int.from_bytes(v, 'little') for v in masks]
    positions = {p: j for j, p in enumerate(ells)}
    qmask = {}
    for q in {q for m in ms for q in factors(m)}:
        t = bytearray([1])*q
        t[0] = 0
        for j in range(1, (q+1)//2):
            t[j*j % q] = 0
        neg = bytearray((len(ells)+7)//8)
        for j, ell in enumerate(ells):
            if t[ell % q]:
                neg[j//8] |= 1 << (j % 8)
        qmask[q] = int.from_bytes(neg, 'little')
    prob = {}
    for rad in {factors(m) for m in ms}:
        bad = 0
        for q in rad:
            bad ^= qmask[q]
        for q in rad:
            if q in positions:
                bad &= ~(1 << positions[q])
        rejected = sum((bad & mask).bit_count() << j for j, mask in enumerate(masks))
        prob[rad] = float(Fraction(total - rejected, total)**k)
    for label, offset, rows in (('true', R, comp), ('delete', 0, deleted),
                                ('signed', 0, comp + comp[:R])):
        counts = [offset]*B
        ref = {0: 1.}
        for rad, count in Counter(factors(m) for m in rows).items():
            q = prob[rad]
            a, b = q*(1-q)**2, q*q*(1-q)
            nxt = Counter()
            for j, v in ref.items():
                nxt[j] += (1-a-b)*v
                if j+count <= 96:
                    nxt[j+count] += a*v
                if j-count >= -96:
                    nxt[j-count] += b*v
            ref = nxt
        assert abs(1-sum(ref.values())) < 1.e-9
        for m in rows:
            bits = hits[m]
            while bits:
                idx = bits.bit_length()-1
                counts[idx] += 1
                bits ^= 1 << idx
        hist = Counter(counts)
        def compare(shift):
            return 1-sum(min(mass/B, ref.get(z-shift, 0.)) for z, mass in hist.items())
        print(n, M, k, label, offset, B,
              *(f'{v:.7f}' for v in (compare(0), compare(offset), hist[0]/B, ref[0])),
              flush=True)


if __name__ == '__main__' and '--medium' in argv:
    print('N M k model R batches TV_emp TV_emp_shifted T0_emp Y0')
    for n in (128, 512, 2048, 3642, 8160, 8192):
        helpers['simulate'](n, 32768, medium)
elif __name__ == '__main__':
    print('N M k uneven model R TV(T,Y) TV(T,Y+R) Pr(T=0) Pr(Y=0)')
    for n in (28, 38, 52):
        run(n)
        run(n, uneven=True)
    run(1196, [1181, 1091, 1031, 41])
    run(255854, [255839, 255763, 254489, 255667, 253049, 238837, 599])
