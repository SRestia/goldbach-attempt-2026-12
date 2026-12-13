# Recovered numerical designs. Original formulas and model choices retained, including known limitations.
# Each section is independent. See SALV.md for corrections.

# NW01 8f693f06-f4c4-465e-92d3-79a7a80c23af
if __name__ == "__main__":
    print("\n--- NW01 ---")
    import math
    import cmath
    import random
    import numpy as np

    def sieve_spf(N):
        spf = np.arange(N + 1, dtype=np.int32)
        for i in range(2, int(N**0.5) + 1):
            if spf[i] == i:
                spf[i*i::i] = np.minimum(spf[i*i::i], i)
        return spf

    def compute_omega_mu2(N, spf):
        omega = np.zeros(N + 1, dtype=np.int16)
        mu2 = np.ones(N + 1, dtype=np.int8)
        for x in range(2, N + 1):
            p = spf[x]
            prev = x // p
            omega[x] = omega[prev] + 1
            if spf[prev] == p:
                mu2[x] = 0
            else:
                mu2[x] = mu2[prev]
        return omega, mu2

    def singular_series(n, spf):
        # S(n) = 2 * C2 * prod_{p|n, p>2} (p-1)/(p-2)
        C2 = 0.6601618158468695739278121100145557784326
        val = 2.0 * C2
        x = n
        while x > 1:
            p = int(spf[x])
            if p > 2:
                val *= (p - 1.0) / (p - 2.0)
            while x % p == 0:
                x //= p
        return val

    def test_key1(N_list):
        maxN = max(N_list)
        spf = sieve_spf(maxN)
        omega, mu2 = compute_omega_mu2(maxN, spf)
        primes_mask = (omega == 1)
        print("=== KEY 1: Rough-Number Generating Function P_n(z) ===")
        for n in N_list:
            # Choose y = exp(sqrt(log n)) or slightly tuned so u = floor(log n / log y) is reasonable
            # For n ~ 10^5 - 2*10^6, log n ~ 11.5 - 14.5, sqrt(log n) ~ 3.4 - 3.8
            # Let's try y = int(math.exp(1.2 * math.sqrt(math.log(n)))) -> y ~ 60 to 95, u ~ 3
            # Better: test y such that u = 4 and u = 5 (e.g. y = 23 or y = 31) so P_n(z) has rich composite structure!
            for y in [19, 31, 53]:
                u = int(math.log(n) / math.log(y))
                if u < 3:
                    continue
                r = 1.0 / math.log(u) if u > 1 else 0.5
                # Valid m: 1 < m < n, spf[m] > y, spf[n-m] > y, mu2[m]=1, mu2[n-m]=1
                idx = np.arange(2, n - 1)
                comp = n - idx
                rough = (spf[idx] > y) & (spf[comp] > y) & (mu2[idx] == 1) & (mu2[comp] == 1)
                om1 = omega[idx[rough]]
                om2 = omega[comp[rough]]
                om_sum = om1 + om2
                
                # Count G_{k, l}
                G11 = int(np.sum((om1 == 1) & (om2 == 1)))
                G_total_all = int(np.sum(primes_mask[idx] & primes_mask[comp]))
                
                # Compute P_n(-r) for true primes
                P_true_neg = float(np.sum((-r) ** om_sum))
                P_true_pos = float(np.sum((r) ** om_sum))
                
                # Selberg 1 + lambda(m): weight = 1 + (-1)^om1
                w_selb = 1.0 + ((-1.0) ** om1)
                P_selb_neg = float(np.sum(w_selb * ((-r) ** om_sum)))
                
                # Reflection weight 1 - lambda(m)lambda(n-m): weight = 1 - (-1)^(om1 + om2)
                w_refl = 1.0 - ((-1.0) ** om_sum)
                P_refl_neg = float(np.sum(w_refl * ((-r) ** om_sum)))
                
                # Surgical shadow w_half: removes (1,1) pairs, keeps all unpaired primes intact
                P_shadow_neg = P_true_neg - (r ** 2) * G11
                
                # Construct a greedy low-discrepancy U subset of primes < n with U \cap (n-U) = empty
                # Pair Goldbach pairs (p, n-p) with p < n/2; alternate signs to keep interval discrepancy ~ O(1)!
                primes = np.nonzero(primes_mask[:n])[0]
                in_U = np.zeros(n, dtype=np.int8)
                bal = 0
                # First handle Goldbach pairs
                gp_mask = np.zeros(n, dtype=bool)
                for p in primes:
                    if p < n - p and primes_mask[n - p]:
                        gp_mask[p] = True
                        gp_mask[n - p] = True
                # Greedy interval balancing: walk p from 2 to n-1, assign unpaired and paired
                # For pairs (p, n-p), decide when we see p < n/2
                rng = random.Random(42)
                for p in primes:
                    if p == n // 2:
                        continue
                    if gp_mask[p]:
                        if p < n - p:
                            # pick p or n-p randomly or balanced
                            if bal <= 0:
                                in_U[p] = 1
                                bal += 1
                            else:
                                in_U[n - p] = 1
                                bal -= 1
                    else:
                        if bal <= 0:
                            in_U[p] = 1
                            bal += 1
                        else:
                            bal -= 1
                # Verify U cap (n-U) == empty
                assert np.sum(in_U[idx] & in_U[comp]) == 0
                
                # Now compute P_n^{[2U]}(z) where prime indicator (om==1) is replaced by 2*1_U(m),
                # keeping composites unchanged (additive prime-replacement model), AND also full Euler lift!
                m_r = idx[rough]
                c_r = comp[rough]
                
                # Model U1: replace om==1 weight z by 2*z*1_U(p) (so composites stay z^om)
                f1 = np.where(om1 == 1, 2.0 * in_U[m_r], 1.0)
                f2 = np.where(om2 == 1, 2.0 * in_U[c_r], 1.0)
                P_U1_neg = float(np.sum(f1 * f2 * ((-r) ** om_sum)))
                # Complement U_bar
                f1b = np.where(om1 == 1, 2.0 * (1 - in_U[m_r]), 1.0)
                f2b = np.where(om2 == 1, 2.0 * (1 - in_U[c_r]), 1.0)
                P_U1b_neg = float(np.sum(f1b * f2b * ((-r) ** om_sum)))
                
                # Check discrete Fourier circle |z| = r with M = 2*u nodes
                M = 2 * u
                nodes = [r * cmath.exp(2j * math.pi * j / M) for j in range(M)]
                # Exact recovery of G11 via DFT on circle
                rec_true = 0j
                rec_U1 = 0j
                max_diff_U1 = 0.0
                for j, zj in enumerate(nodes):
                    val_t = np.sum(zj ** om_sum)
                    val_u = np.sum(f1 * f2 * (zj ** om_sum))
                    rec_true += cmath.exp(-2j * math.pi * 2 * j / M) * val_t
                    rec_U1 += cmath.exp(-2j * math.pi * 2 * j / M) * val_u
                    max_diff_U1 = max(max_diff_U1, abs(val_u - val_t))
                rec_true = (rec_true / (M * r * r)).real
                rec_U1 = (rec_U1 / (M * r * r)).real
                
                scale = (r ** 2) * G11
                print(f"n={n:7d}, y={y:2d}, u={u}, r={r:.3f}, G11={G11:5d} | "
                      f"P(-r)/(r^2 G11): True={P_true_neg/scale:+.3f}, "
                      f"Shadow={P_shadow_neg/scale:+.3f}, "
                      f"U={P_U1_neg/scale:+.3f}, Ubar={P_U1b_neg/scale:+.3f}, Avg(U,Ubar)={0.5*(P_U1_neg+P_U1b_neg)/scale:+.3f}, "
                      f"1+lam={P_selb_neg/scale:+.3f}, 1-ll={P_refl_neg/scale:+.3f} | "
                      f"DFT: true={rec_true:.1f}, U={rec_U1:.1f}, max|dP|/(r^2 G11)={max_diff_U1/scale:.3f}")

    def test_key2(n=65536):
        print("\n=== KEY 2: Minor-Arc Reflection Asymmetry E_min(w; Q) ===")
        spf = sieve_spf(n)
        omega, _ = compute_omega_mu2(n, spf)
        primes_mask = (omega == 1)
        
        # Build weights of length n
        w_P = primes_mask[:n].astype(np.float64)
        w_P[0] = 0
        w_P[1] = 0
        
        # Build low-discrepancy U (random on pairs/unpaired or balanced)
        rng = random.Random(123)
        in_U = np.zeros(n, dtype=np.float64)
        bal = 0
        for p in range(2, n):
            if primes_mask[p]:
                if p == n // 2:
                    continue
                if primes_mask[n - p]:
                    if p < n - p:
                        if bal <= 0:
                            in_U[p] = 1.0
                            bal += 1
                        else:
                            in_U[n - p] = 1.0
                            bal -= 1
                else:
                    if bal <= 0:
                        in_U[p] = 1.0
                        bal += 1
                    else:
                        bal -= 1
        w_2U = 2.0 * in_U
        
        # Build surgical shadow w_half
        w_half = w_P.copy()
        bal = 0
        for p in range(2, n // 2):
            if primes_mask[p] and primes_mask[n - p]:
                if bal <= 0:
                    w_half[p] = 2.0
                    w_half[n - p] = 0.0
                    bal += 1
                else:
                    w_half[p] = 0.0
                    w_half[n - p] = 2.0
                    bal -= 1
        if primes_mask[n // 2]:
            w_half[n // 2] = 0.0

        # Build reflection weight on primes: w_ref(p) = (1 + lambda(n-p)) * 1_P(p)
        lam = np.where(omega[:n] % 2 == 0, 1.0, -1.0)
        lam[0] = 0.0
        w_ref = np.zeros(n, dtype=np.float64)
        for p in range(2, n):
            if primes_mask[p]:
                w_ref[p] = 1.0 + lam[n - p]

        # Exact Fourier transform via zero-padded FFT of size N_fft = 2*n
        N_fft = 2 * n
        # Define major arcs M_Q: fractions a/q with q <= Q, |alpha - a/q| <= Q / n
        Q = int(n ** 0.25)  # e.g. Q = 16 for n = 65536
        is_major = np.zeros(N_fft, dtype=bool)
        for q in range(1, Q + 1):
            for a in range(q):
                if math.gcd(a, q) == 1:
                    center = (a / q) * N_fft
                    width = (Q / n) * N_fft
                    lo = int(math.floor(center - width))
                    hi = int(math.ceil(center + width))
                    for k in range(lo, hi + 1):
                        is_major[k % N_fft] = True

        freqs = np.arange(N_fft) / N_fft
        phase = np.exp(-2j * np.pi * n * freqs)

        G_true = int(np.sum(w_P * w_P[::-1])) # wait: w[m]*w[n-m]
        G_exact = float(np.sum(w_P[1:n] * w_P[n-1:0:-1]))
        Sn = singular_series(n, spf)
        HL = Sn * n / (math.log(n) ** 2)
        print(f"n={n}, Q={Q}, major_arc_frac={np.mean(is_major):.4f}, G(n)={G_exact:.0f}, HL_pred={HL:.1f}")

        for name, w in [("Primes 1_P", w_P), ("U-model 2*1_U", w_2U), ("Shadow w_half", w_half), ("Refl (1+lam(n-p))1_P", w_ref)]:
            S = np.fft.fft(w, n=N_fft)
            # Note: sum_{m1+m2=n} w(m1)w(m2) = (1/N_fft) sum_k S[k]^2 * exp(-2pi i n k / N_fft)
            # Wait: np.fft.fft computes sum w[m] exp(-2pi i m k / N_fft), so inverse uses +2pi i n k / N_fft!
            integrand = (S ** 2) * np.exp(2j * np.pi * n * freqs)
            R_tot = np.mean(integrand).real
            E_maj = np.mean(integrand[is_major]).real * np.mean(is_major)
            E_min = np.mean(integrand[~is_major]).real * np.mean(~is_major)
            L2_min = np.mean(np.abs(S[~is_major]) ** 2) * np.mean(~is_major)
            cos_bias = E_min / L2_min if L2_min > 0 else 0.0
            # Check max interval discrepancy vs w_P
            diff_cum = np.cumsum(w - w_P)
            disc_int = float(np.max(diff_cum) - np.min(diff_cum))
            print(f"  {name:22s}: R_w(n)={R_tot:7.1f} | E_maj={E_maj:7.1f} | E_min={E_min:+8.1f} | "
                  f"L2_min={L2_min:8.1f} | cos_bias={cos_bias:+.5f} | int_disc={disc_int:6.1f}")

    if __name__ == "__main__":
        test_key1([100000, 500000, 1000000])
        test_key2(65536)
        test_key2(262144)

# T3N eb496e2d-03b9-41bd-a91e-842b381cc2eb
if __name__ == "__main__":
    print("\n--- T3N ---")

    import math, cmath

    N = 2000000
    L = math.log(N)
    z = int(math.exp(0.35 * (L ** 0.8)))
    z0 = int(math.exp(math.sqrt(L)))
    print(f'N={N}, L={L:.4f}, z={z}, z0={z0}, u=L/log(z)={L/math.log(z):.3f}')

    # Sieve smallest prime factor up to N
    spf = list(range(N + 1))
    for i in range(2, int(N**0.5) + 1):
        if spf[i] == i:
            for j in range(i*i, N + 1, i):
                if spf[j] == j:
                    spf[j] = i

    # Compute mu, omega, R_z, R_z0 on (N/2, N) and primes on (1, N/2)
    is_prime = bytearray(N + 1)
    for i in range(2, N + 1):
        if spf[i] == i:
            is_prime[i] = 1

    # V(z0)
    V_z0 = 1.0
    for p in range(2, z0 + 1):
        if is_prime[p]:
            V_z0 *= (1.0 - 1.0 / p)

    # Singular series S(N)
    C2 = 0.6601618158468696
    S_N = 2.0 * C2
    tmp = N
    while tmp % 2 == 0:
        tmp //= 2
    d = 3
    while d * d <= tmp:
        if tmp % d == 0:
            S_N *= (d - 1.0) / (d - 2.0)
            while tmp % d == 0:
                tmp //= d
        d += 2
    if tmp > 2:
        S_N *= (tmp - 1.0) / (tmp - 2.0)
    M = S_N * N / (2.0 * L)
    print(f'S(N)={S_N:.4f}, M={M:.2f}, V(z0)={V_z0:.4f}')

    # Collect W_k for True primes, HA2, Reflection weight on z-rough r in (N/2, N)
    Kmax = 20
    W_true = [0.0] * (Kmax + 1)
    W_ha2 = [0.0] * (Kmax + 1)
    W_refl = [0.0] * (Kmax + 1)
    W_rand = [0.0] * (Kmax + 1) # baseline 1 (uniform weight on m)

    for r in range(N // 2 + 1, N):
        if spf[r] <= z:
            continue
        # factor r, check squarefree and count omega
        x = r
        om = 0
        sqf = True
        while x > 1:
            p = spf[x]
            x //= p
            if x % p == 0:
                sqf = False
                break
            om += 1
        if not sqf:
            continue
        m = N - r
        mu_r = -1 if (om % 2 == 1) else 1
        if is_prime[m]:
            wm = math.log(m)
            W_true[om] += wm
            W_refl[om] += wm * (1 + mu_r)
        if m > 1 and spf[m] > z0:
            br = 1.0 / V_z0
            ar = br * (1 + mu_r) # since z > z0, R_z0(r) = 1
            W_ha2[om] += ar
        W_rand[om] += 1.0

    print('k | W_true/M | W_ha2/M | W_refl/M | W_unif/M')
    for k in range(1, 10):
        if W_true[k] > 0 or W_ha2[k] > 0 or W_rand[k] > 0:
            print(f'{k} | {W_true[k]/M:8.4f} | {W_ha2[k]/M:8.4f} | {W_refl[k]/M:8.4f} | {W_rand[k]/M:8.4f}')

    def eval_P(W, y):
        return sum(W[k] * (y ** k) for k in range(1, len(W)))

    def eval_dP(W, y):
        return sum(k * W[k] * (y ** (k - 1)) for k in range(1, len(W)))

    pts = [-1.0, 0.5, 1.0, 1.5, 2.0, 1j, cmath.exp(1j * math.pi / 3)]
    print('\ny          | P_true/M          | P_ha2/M           | (P_ha2-P_true)/M  | P_refl/M')
    for y in pts:
        pt = eval_P(W_true, y) / M
        ph = eval_P(W_ha2, y) / M
        pr = eval_P(W_refl, y) / M
        diff = ph - pt
        if isinstance(y, complex):
            print(f'{y.real:+.2f}{y.imag:+.2f}i | {pt.real:+8.4f}{pt.imag:+7.4f}i | {ph.real:+8.4f}{ph.imag:+7.4f}i | {abs(diff):8.4f}          | {pr.real:+8.4f}{pr.imag:+7.4f}i')
        else:
            print(f'{y:+10.2f} | {pt:+17.4f} | {ph:+17.4f} | {diff:+17.4f} | {pr:+17.4f}')

    dt = eval_dP(W_true, 1.0) / M
    dh = eval_dP(W_ha2, 1.0) / M
    dr = eval_dP(W_refl, 1.0) / M
    print(f"\nP'(1)/M: true={dt:.4f}, ha2={dh:.4f} (diff={dh-dt:+.4f}), refl={dr:.4f} (diff={dr-dt:+.4f})")

# T3N1 bba0e754-6b19-494e-84b9-671426d79412
if __name__ == "__main__":
    print("\n--- T3N1 ---")

    import math, numpy as np

    N = 1000000
    L = math.log(N)
    z = int(math.exp(0.35 * L**0.8)) # ~ 17 for N=10^6; let's also check z=30
    print(f'N={N}, L={L:.3f}, z_formula={z}')

    # Sieve primes, mu, P_min up to N
    is_prime = np.ones(N + 1, dtype=bool)
    is_prime[:2] = False
    spf = np.zeros(N + 1, dtype=np.int32)
    mu = np.ones(N + 1, dtype=np.int8)
    for i in range(2, N + 1):
        if spf[i] == 0:
            spf[i] = i
            if i * i <= N:
                for j in range(i * i, N + 1, i):
                    if spf[j] == 0:
                        spf[j] = i
    for i in range(2, N + 1):
        p = spf[i]
        prev = i // p
        if prev % p == 0:
            mu[i] = 0
        else:
            mu[i] = -mu[prev]

    for z_val in [z, 50]:
        Rz = (spf > z_val).astype(np.float64)
        Rz[0] = Rz[1] = 0.0
        fz = mu.astype(np.float64) * Rz

        # --- IDEA 1: Vaughan bilinear matrix K(u,v) = fz(N - u*v) ---
        U1, U2 = 500, 1000
        V1, V2 = 500, 1000
        u = np.arange(U1, U2)
        v = np.arange(V1, V2)
        idx = N - np.outer(u, v)
        valid = (idx > N // 2) & (idx < N)
        # Wait: u*v in [250000, 1000000], so N - u*v in [0, 750000]. Restrict to N/2 < N-uv < N => uv < N/2!
        U1, U2 = 300, 700
        V1, V2 = 300, 700
        u = np.arange(U1, U2)
        v = np.arange(V1, V2)
        idx = N - np.outer(u, v)
        mask = (idx > N // 2) & (idx < N)
        Kf = np.where(mask, fz[np.clip(idx, 0, N)], 0.0)
        Kp = np.where(mask, Rz[np.clip(idx, 0, N)], 0.0)

        def spec_entropy(K):
            G = K.T @ K
            tr1 = np.trace(G)
            tr2 = np.sum(G * G) # Tr(G^2) = ||K||_{S4}^4
            S2 = -math.log(tr2 / (tr1 * tr1))
            s = np.linalg.svd(K, compute_uv=False)
            lam1 = (s[0]**2) / tr1
            return S2, lam1, tr1

        S2_f, l1_f, tr_f = spec_entropy(Kf)
        S2_p, l1_p, tr_p = spec_entropy(Kp)
        print(f'[Idea 1, z={z_val}] True fz: S2={S2_f:.3f}, lam1={l1_f:.5f} | HA2(K+): S2={S2_p:.3f}, lam1={l1_p:.5f} | log(U)={math.log(U2-U1):.3f}, 1.6logL={1.6*math.log(L):.3f}')

        # --- IDEA 2: Bipartite rough factorization (d, b) for d in [D, 2D) ---
        w = np.zeros(N + 1, dtype=np.float64)
        primes = (spf == np.arange(N + 1)) & (np.arange(N + 1) >= 2)
        w[primes] = np.log(np.arange(N + 1)[primes])
        # HA2: z0 = int(exp(sqrt(L))) ~ 41
        z0 = int(math.exp(math.sqrt(L)))
        Rz0 = (spf > z0).astype(np.float64)
        Rz0[0] = Rz0[1] = 0.0
        Vz0 = np.prod([1.0 - 1.0/p for p in range(2, z0+1) if spf[p]==p])
        # a_r^HA2 = b_r * (1 + mu(r)*Rz0(r)), b_r = Vz0^-1 * Rz0(N-r)
        r_arr = np.arange(N + 1)
        b_vec = Rz0[N - r_arr] / Vz0
        a_ha2 = b_vec * (1.0 + mu * Rz0)

        for D in [max(z_val + 1, 60), 200]:
            d_list = np.array([d for d in range(D, 2*D) if spf[d] > z_val and mu[d] != 0])
            b_min, b_max = N // (4 * D), N // D
            b_list = np.array([b for b in range(b_min, b_max) if spf[b] > z_val and mu[b] != 0])
            if len(d_list) < 5 or len(b_list) < 5:
                continue
            # Sample up to 800 b's for speed
            if len(b_list) > 800:
                b_list = b_list[::len(b_list)//800]
            prod = np.outer(d_list, b_list)
            in_rng = (prod > N // 2) & (prod < N)
            # True primes A_j(b)
            W_true = np.where(in_rng, w[N - np.clip(prod, 0, N)], 0.0)
            W_ha2  = np.where(in_rng, a_ha2[np.clip(prod, 0, N)], 0.0)
            W_b    = np.where(in_rng, b_vec[np.clip(prod, 0, N)], 0.0)
            A_true = W_true.sum(axis=0)
            A_ha2  = W_ha2.sum(axis=0)
            A_bar  = W_b.sum(axis=0) # smooth baseline proportional to number of valid d's
            # Filter b with A_bar > 0
            ok = A_bar > 0
            A_true, A_ha2, A_bar = A_true[ok], A_ha2[ok], A_bar[ok]
            mu_b = mu[b_list[ok]].astype(np.float64)
            p_true = A_true / A_true.sum()
            p_ha2  = A_ha2 / A_ha2.sum()
            p_bar  = A_bar / A_bar.sum()
            def kl_chi2(p, q):
                m = p > 0
                kl = np.sum(p[m] * np.log(p[m] / q[m]))
                chi2 = np.sum((p - q)**2 / q)
                return kl, chi2
            kl_t, c2_t = kl_chi2(p_true, p_bar)
            kl_h, c2_h = kl_chi2(p_ha2, p_bar)
            # Signed correlation B_j / Z_j
            corr_t = np.sum(p_true * mu_b)
            corr_h = np.sum(p_ha2 * mu_b)
            print(f'[Idea 2, z={z_val}, D={D} (|D|={len(d_list)},|B|={len(A_bar)})] True: KL={kl_t:.4f}, chi2={c2_t:.4f}, B/Z={corr_t:+.4f} | HA2: KL={kl_h:.4f}, chi2={c2_h:.4f}, B/Z={corr_h:+.4f}')

# T3N2 07ddb512-a298-4d40-8e50-a379cc5aee6d
if __name__ == "__main__":
    print("\n--- T3N2 ---")

    import math, random
    random.seed(42)

    N = 200000
    L = math.log(N)
    z = int(math.exp(0.35 * (L ** 0.8)))
    print(f'N={N}, L={L:.3f}, z={z}')

    # Sieve up to 20*N for q <= 20
    MAXN = 20 * N + 100
    spf = list(range(MAXN))
    for i in range(2, int(MAXN**0.5) + 1):
        if spf[i] == i:
            for j in range(i*i, MAXN, i):
                if spf[j] == j:
                    spf[j] = i

    def is_prime(n):
        return n >= 2 and spf[n] == n

    def mu_and_rough(n, z_cut, allow_q=None):
        # returns (mu(n), is_rough) where allow_q allows at most one factor of allow_q <= z_cut
        if n <= 1:
            return (1, True)
        m = 1
        rough = True
        x = n
        while x > 1:
            p = spf[x]
            cnt = 0
            while x % p == 0:
                x //= p
                cnt += 1
            if cnt >= 2:
                return (0, False)
            m = -m
            if p <= z_cut and p != allow_q:
                rough = False
        return (m, rough)

    # Precompute Lambda(n) and (Lambda*Lambda)(n) and (mu*log^2)(n) up to MAXN?
    # Even simpler: check our exact identity for primes q in (2, 20] not dividing N!
    qs = [q for q in range(3, 20) if is_prime(q) and N % q != 0]
    print('qs:', qs)

    # Compute B_{0,z}(N) = 0.5 * sum_{m < N/2} Lambda(m) mu(N-m) R_z(N-m) (using primes m for w(m)=1_P*log)
    # First let's compute with full Lambda(m) so identity is exact!
    Lam = [0.0] * (MAXN)
    for p in range(2, MAXN):
        if spf[p] == p:
            lp = math.log(p)
            pk = p
            while pk < MAXN:
                Lam[pk] = lp
                pk *= p

    # Compute B0z(N) with Lambda
    B0z_N = 0.0
    T0z_N = 0.0
    P_N = 0.0
    for m in range(2, N // 2):
        if Lam[m] > 0:
            r = N - m
            mu_r, rough = mu_and_rough(r, z)
            if rough:
                B0z_N += 0.5 * Lam[m] * mu_r
                T0z_N += 0.5 * Lam[m] * abs(mu_r)
            if is_prime(r):
                P_N += Lam[m]

    # Singular series S(N)
    C2 = 0.6601618158468695
    S_N = 2 * C2
    x = N
    while x % 2 == 0: x //= 2
    p = 3
    while p * p <= x:
        if x % p == 0:
            S_N *= (p - 1) / (p - 2)
            while x % p == 0: x //= p
        p += 2
    if x > 1:
        S_N *= (x - 1) / (x - 2)
    M = S_N * N / (2 * L)
    print(f'M={M:.2f}, P_N={P_N:.2f}, B0z(N)={B0z_N:.2f} (ratio {B0z_N/M:.4f}), T0z(N)={T0z_N:.2f} (ratio {T0z_N/M:.4f})')

# T3N3 b770465d-c3fc-4021-8e5c-64b5e93f0d78
if __name__ == "__main__":
    print("\n--- T3N3 ---")

    import math

    def run_test(N, A1, A2, C1, C2, z, w0):
        # Sieve primes and mobius up to N
        is_prime = bytearray(b'\x01') * (N + 1)
        is_prime[0] = is_prime[1] = 0
        for i in range(2, int(N**0.5) + 1):
            if is_prime[i]:
                is_prime[i*i:N+1:i] = bytearray(len(is_prime[i*i:N+1:i]))
        primes = [i for i in range(2, N+1) if is_prime[i]]
        # Rough check and mobius for A and C
        small_p = [p for p in primes if p <= z]
        w0_p = [p for p in primes if p <= w0]
        def is_rough(n):
            for p in small_p:
                if n % p == 0: return False
            return True
        def mobius(n):
            m = 1
            d = 2
            x = n
            while d * d <= x:
                if x % d == 0:
                    x //= d
                    if x % d == 0: return 0
                    m = -m
                d += 1 if d == 2 else 2
            if x > 1: m = -m
            return m
        A = [a for a in range(A1, A2) if is_rough(a) and mobius(a) != 0]
        C = [c for c in range(C1, C2) if is_rough(c) and mobius(c) != 0]
        muA = [mobius(a) for a in A]
        muC = [mobius(c) for c in C]
        # Singular series / local sieve weight up to w0
        # W_loc(m) = (prod_{p<=w0, p|N} p/(p-1)) * (prod_{p<=w0, p not| N} (p-1)/(p-2)) * 1_{(m, P(w0))=1}
        #Wait: for m = N - ac where (ac, P(z))=1 (and w0 <= z), p|N => p not| m automatically!
        # For p not| N, p not| m with prob (p-2)/(p-1) over (ac, p)=1.
        loc_mult = 1.0
        for p in w0_p:
            if p == 2:
                loc_mult *= 2.0
            elif N % p == 0:
                loc_mult *= p / (p - 1.0)
            else:
                loc_mult *= (p - 1.0) / (p - 2.0)
        # Wait: E[w(N-ac) | (ac, P(z))=1] = prod_{p<=z, p|N} p/(p-1) * prod_{p<=z, p not|N} p*(p-2)/(p-1)^2 * ...
        # Actually let's normalize empirically or by exact local indicator 1_{(m, P(w0))=1}
        def coprime_w0(m):
            for p in w0_p:
                if m % p == 0: return 0.0
            return 1.0
        # Build matrices K for:
        # 1. True primes, centered by constant mean
        # 2. True primes, centered by w0-sieve model (c * 1_{(m, P(w0))=1})
        # 3. Reflection weight w(N-ac)*(1 + mu(a)mu(c)), centered by w0-sieve model
        # 4. HA2 weight b_r*(1 + mu(a)mu(c)) where b_r = 1_{P^-(N-r)>z1}, centered by b_r
        z1 = int(math.exp(math.sqrt(math.log(N))))
        z1_p = [p for p in primes if p <= z1]
        def is_rough_z1(m):
            for p in z1_p:
                if m % p == 0: return 0.0
            return 1.0

        nA, nC = len(A), len(C)
        # Compute raw w and sieve indicator on valid pairs (N/2 < ac < N)
        W_raw = [[0.0]*nC for _ in range(nA)]
        S_w0 = [[0.0]*nC for _ in range(nA)]
        B_ha2 = [[0.0]*nC for _ in range(nA)]
        valid = [[False]*nC for _ in range(nA)]
        sum_w = 0.0; sum_s = 0.0; sum_b = 0.0; cnt = 0
        for i, a in enumerate(A):
            for j, c in enumerate(C):
                r = a * c
                if N // 2 < r < N:
                    valid[i][j] = True
                    m = N - r
                    cnt += 1
                    wval = math.log(m) if is_prime[m] else 0.0
                    sval = coprime_w0(m)
                    bval = is_rough_z1(m)
                    W_raw[i][j] = wval
                    S_w0[i][j] = sval
                    B_ha2[i][j] = bval
                    sum_w += wval; sum_s += sval; sum_b += bval
        mean_w = sum_w / cnt
        c_w0 = sum_w / sum_s
        c_ha2 = sum_w / sum_b

        def box_stats(M_mat, label):
            # Compute Tr((M M^T)^2) excluding diagonal i1==i2 or j1==j2, and full Tr
            # Full = sum_{i1,i2} (sum_j M[i1,j]*M[i2,j])^2
            # Off-diag (i1!=i2 and j1!=j2):
            # = sum_{i1!=i2} [ (sum_j M[i1,j]M[i2,j])^2 - sum_j (M[i1,j]M[i2,j])^2 ]
            full = 0.0
            off = 0.0
            diag = 0.0
            row_sq = [sum(M_mat[i][j]**2 for j in range(nC)) for i in range(nA)]
            for i1 in range(nA):
                r1 = M_mat[i1]
                # i1 == i2
                s_sq = row_sq[i1]**2
                full += s_sq
                diag += s_sq
                for i2 in range(i1 + 1, nA):
                    r2 = M_mat[i2]
                    dot = 0.0
                    dot2 = 0.0
                    for j in range(nC):
                        prod = r1[j] * r2[j]
                        dot += prod
                        dot2 += prod * prod
                    full += 2.0 * dot * dot
                    off += 2.0 * (dot * dot - dot2)
                    diag += 2.0 * dot2
            # Normalize by unsigned box norm of W_raw (off-diagonal)
            return full, off, diag

        # Unsigned reference
        _, off_ref, _ = box_stats(W_raw, 'unsigned')
        # 1. Const-centered true primes
        K_const = [[(W_raw[i][j] - mean_w) if valid[i][j] else 0.0 for j in range(nC)] for i in range(nA)]
        _, off_const, diag_const = box_stats(K_const, 'const')
        # 2. w0-sieve centered true primes
        K_sieve = [[(W_raw[i][j] - c_w0 * S_w0[i][j]) if valid[i][j] else 0.0 for j in range(nC)] for i in range(nA)]
        _, off_sieve, diag_sieve = box_stats(K_sieve, 'sieve')
        # 3. Reflection centered by w0-sieve
        K_refl = [[(W_raw[i][j]*(1 + muA[i]*muC[j]) - c_w0 * S_w0[i][j]) if valid[i][j] else 0.0 for j in range(nC)] for i in range(nA)]
        _, off_refl, _ = box_stats(K_refl, 'refl')
        # 4. HA2 centered by b_r
        K_ha2 = [[(c_ha2 * B_ha2[i][j] * muA[i]*muC[j]) if valid[i][j] else 0.0 for j in range(nC)] for i in range(nA)]
        _, off_ha2, _ = box_stats(K_ha2, 'ha2')

        print(f'N={N}, z={z}, w0={w0}, z1={z1}, |A|={nA}, |C|={nC}, pairs={cnt}, off_unsigned={off_ref:.2e}')
        print(f'  True primes (const-centered): off/unsigned = {off_const/off_ref:+.5f}, (off/uns)^(1/4) = {(abs(off_const)/off_ref)**0.25:.4f}')
        print(f'  True primes (w0-sieve cent.): off/unsigned = {off_sieve/off_ref:+.5f}, (off/uns)^(1/4) = {(abs(off_sieve)/off_ref)**0.25:.4f}')
        print(f'  Reflection  (w0-sieve cent.): off/unsigned = {off_refl/off_ref:+.5f}, (off/uns)^(1/4) = {(abs(off_refl)/off_ref)**0.25:.4f}')
        print(f'  HA2 shadow  (b_r centered)  : off/unsigned = {off_ha2/off_ref:+.5f}, (off/uns)^(1/4) = {(abs(off_ha2)/off_ref)**0.25:.4f}')

    run_test(2000000, 600, 1200, 1200, 2400, 19, 19)
    run_test(5000000, 1000, 2000, 2000, 4000, 23, 23)
