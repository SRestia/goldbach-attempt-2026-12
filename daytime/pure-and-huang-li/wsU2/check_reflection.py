"""Independent finite checks for reflection rank and rational denominators."""
from fractions import Fraction
from math import prod
from check_graph import factor_table
from check_trades import primes_table


def exponent_rows(limit, prime):
    spf = factor_table(limit)
    rows = [{}, {}]
    for m in range(2, limit+1):
        p = 2 if m % 2 == 0 else spf[m] or m
        assert prime[p]
        row = rows[m//p].copy()
        row[p] = 1 + row.get(p, 0)
        rows.append(row)
    return rows


def dimension(rows, n, prime, modulus, full):
    # Sparse echelon form, highest prime column first.
    basis = {}
    for x in range(1, n//2):
        if not full and prime[x] and prime[n-x]:
            continue
        v = rows[x].copy()
        for p, a in rows[n-x].items():
            v[p] = (v.get(p, 0)-a) % modulus
            if not v[p]:
                del v[p]
        while v:
            p = max(v)
            if p not in basis:
                inv = pow(v[p], -1, modulus)
                basis[p] = {q: (a*inv) % modulus for q, a in v.items()}
                break
            scalar = v[p]
            for q, a in basis[p].items():
                b = (v.get(q, 0)-scalar*a) % modulus
                if b:
                    v[q] = b
                else:
                    v.pop(q, None)
    return sum(prime[:n])-len(basis)


def main():
    limit = 1024
    modulus = 65537
    prime = primes_table(modulus)
    assert prime[modulus]
    rows = exponent_rows(limit, prime)
    harmonic = {}
    for n in range(4, limit+1, 2):
        g = sum(prime[p] and prime[n-p] for p in range(2, n//2))
        base = sum(p**(e+1) >= n for p, e in rows[n].items())
        full = dimension(rows, n, prime, modulus, True)
        partial = dimension(rows, n, prime, modulus, False)
        assert full == base and partial == base+g
        if n in (18, 30, 128, 512, 1024):
            print(f"N={n} full={full} partial={partial} off_diagonal_pairs={g}")

        # Only keep factors >= n/2 from the reduced denominator.
        h = sum((Fraction(1, n-p) for p in range(2, n-1) if prime[p]), Fraction())
        harmonic[n] = h
        d = h.denominator
        for p in range(2, n//2):
            if prime[p]:
                while d % p == 0:
                    d //= p
        assert d == prod(q for q in range(n//2, n-1) if prime[q] and prime[n-q])
    print(f"verified {(limit-2)//2} even N, modulus {modulus}")
    q = 101
    residues = []
    for n in range(126, 135, 2):
        h = q*harmonic[n]
        residues.append(h.numerator * pow(h.denominator, -1, q) % q)
    print(f"101*H mod 101, N=126..134 step 2: {residues}")
    assert residues == [0, 0, 1, 1, 0]


if __name__ == "__main__":
    main()
