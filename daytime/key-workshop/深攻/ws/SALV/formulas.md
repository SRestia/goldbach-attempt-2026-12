# SALV 关键公式逐字索引

下列每个行内代码块来自原始 transcript_full.jsonl 对应 step 的 thinking 字段，按 splitlines() 从 1 起数，保留空行。只摘数学片段，去掉外围美元符号。同行不同片段各自独立，不能连读为一个等式。原文包括猜测、错式、已放弃的尝试。判断见 SALV.md，代码公式详见 recovered.py。

## NW01 · 8f693f06-f4c4-465e-92d3-79a7a80c23af · step 1

- L27　`L^2`　`\{0, 2\}`　`\{0, 1\}`　`\{0,2\}`
- L51　`\|w_+\|_2^2 - \|w_-\|_2^2`
- L57　`e(-n\alpha)`
- L109　`-G(n)`　`\frac{n}{q^{1/2} \log n}`　`-\frac{n}{\log^2 n}`　`(\log n)^2`
- L121　`n^{5/4} / (q \log n)`　`n^{1/4}(\log n)^2`　`n^{3/4} q^{1/4}`
- L123　`q \sim n^{1/3}`　`G(n)`　`n + kq`　`k \neq 0`　`+G(n)`
- L137　`n^2 - 4m(n-m) = (n-2m)^2`
- L139　`4pq + k^2 = n^2`　`n^2 - k^2 = 4pq`　`(n/2 - j)(n/2 + j) = pq`
- L141　`M^2 - j^2 = pq`　`\{M-j, M+j\}`　`2M`　`\{1, pq\}`　`2\mathbf{1}_U`　`U`　`c_w(N)`
- L177　`L_w(k) = \sum_{d \mid k} w(d)`　`\log k`　`2\Lambda\mathbf{1}_U`　`2\log p`　`L_w`　`\log k`
- L213　`(1,1)`　`G(n)`
- L231　`-G(n)`
- L233　`U`　`-z_1 z_2 G(n)`　`U'`　`n / (\log n)^{1/2}`
- L243　`\tau_z^{[w]}(m)`　`r = \frac{1}{\log\log n}`　`\mathfrak{S}(n)\frac{n}{(\log n)^2}`　`D_n(z_1, z_2)`
- L251　`y`　`\Omega(m)`　`m < n`　`y = n^{1/3}`　`m`　`S_{0,0}`　`S_{1,0}`　`S_{1,1}`
- L257　`\Phi_{\mathrm{AD}}(w; z_1, z_2; n)`　`\sum \delta(m)\delta(n-m)`　`-G(n)`　`m = p`　`n-m = n-p`
- L259　`y`　`\tau_z^{(y)}(m)`　`y = \exp(10\sqrt{\log n})`　`\Omega(m)`　`u = \frac{1}{10}\sqrt{\log n}`　`P_n(z) = \sum \mu^2(m)\mu^2(n-m)z^{\Omega(m)+\Omega(n-m)}`　`2u`　`2^{2u}`　`n^\varepsilon`
- L261　`\mathcal{D}_u`　`k = 1, 2, \dots, 2u-1`　`a_2(n) = G(n) + O(y)`　`y`　`P_n(k)`　`\delta > 0`　`O(n^{1-\delta/2})`
- L265　`P_n(z)`　`k = 1, \dots, 2u-1`　`\kappa = 2k \asymp 4u`　`k`
- L267　`M = 2u`　`r \le 1`　`\kappa \le 2`　`2^{2u}`　`G(n)`
- L269　`z = -r`　`e^{-2} r^2 \mathfrak{S}(n)\frac{n}{(\log n)^2}`
- L273　`\delta`　`K_w(q; n)`　`P_w(\chi)`
- L275　`\int |S_\Lambda(\alpha)|^2 d\alpha`　`e(-an/q)`　`J(\bar\chi_1, \bar\chi_2) \overline{\chi_1\chi_2}(-n)`　`q \sim [n^{1/4}, n^{1/2}]`　`\Phi_{\mathrm{Jac}}`
- L277　`\Omega`　`L`　`1+\lambda`　`P_n(z)`　`|z| = r`　`z = -r`　`a_2(n) = 0`
- L279　`n \le 2 \cdot 10^6`　`z^2`　`P_n(-r)`　`U`

## NW04-I · b4b12846-3995-4694-b22b-90a59ab5fe9d · step 1

- L19　`\Lambda(d)\Lambda(e)`　`kd + le = n`　`k=1, l=1`　`R_{1,1}(n) > 0`　`n`
- L21　`R_{1,1}(n)`　`(\log n)^2`　`\mathcal{M}_n`　`R_{k,l}(n)`　`v^T \mathcal{M}_n v`　`g(m) g(n-m)`　`g = \Lambda * v`　`v=e_1`　`v=\mathbf{1}`
- L23　`v_k = \mu(k)`　`-\mu(m)\log m`　`g(m) \ge 0`
- L25　`\mathcal{D}(f; m) := (f * \mathbf{1})(m) - \log m`　`\mathcal{D}(\Lambda; m) \equiv 0`　`m`　`U`　`L^2`　`n \log n`
- L43　`\mathcal{H}_n = \ell^2(\{1, \dots, n-1\})`　`J_n`　`\langle \Lambda, J_n \Lambda \rangle`
- L47　`L_n = D_n \Lambda`　`M_n^* J_n M_n`　`L_n`　`L^2`
- L49　`M_n`　`D_n`　`J_n`
- L55　`f = 0`　`f = te_m`　`\langle u, \Lambda \rangle < 0`　`u(m) \ge 0`
- L61　`D_n f = g`　`\langle L_n, (K_n^{-1} + W^{-1})^{-1} L_n \rangle`
- L65　`W`　`\lambda I`　`\lambda > \|K_n\|`
- L67　`1/n`　`f \ge 0`　`(D_n f)(m) \ge f(m)`　`L^2`
- L71　`p > n/2`　`0`　`1`
- L75　`\Lambda_{\text{half}}`　`R_\Lambda(n)`
- L77　`\{m, n-m\}`　`\lambda > 1`
- L87　`x`　`x/(1+x)`　`\lambda > 1`

## NW04-II · d42de2a4-28aa-4e8c-9fc2-2b4b153bdcab · step 1

- L15　`\Lambda * 1 = \log`　`2\mathbf{1}_U`　`2\log p`　`\log p`
- L19　`n`　`n \log n`　`(1+\lambda)`　`\tau(m) + \mathbf{1}_{\square}(m)`　`\log m`
- L47　`u, v \ge 1`　`au + bv = n`　`\sum_{m=1}^{n-1} \log m \log(n-m) \sim n(\log n)^2`
- L53　`\mathbf{R}(n)`　`R_{u,v}(n) = \sum_{au+bv=n} \Lambda(a)\Lambda(b)`　`c`　`\sum_{m=1}^{n-1} (c * \Lambda)(m) (c * \Lambda)(n-m)`　`c`　`c_u = \mathbf{1}_{u=1}`
- L55　`(\mu * \Lambda)(m) = -\mu(m) \log m`
- L65　`v_1(a) = \sqrt{\Lambda(a)\Lambda(n-a)}`　`\|v_1\|_2^2 = R(n)`　`w`　`R(n) \ge |\langle v_1, w \rangle|^2 / \|w\|_2^2`
- L95　`d_t(m)`　`t`　`O(t^2)`　`\Lambda(m)/\log m`　`D_t(n)`　`t`　`d_0(m)`　`D_t(n)`　`n \ge 3`
- L107　`d_{-1}(m)`　`t = -1`　`d_t(m)`　`t^{\omega(m)}`
- L109　`N_2(n)`　`\omega(m) + \omega(n-m) = 2`　`t`
- L133　`2`　`2 + 2t\log\log n`　`t = (4\log\log n)^{-1}`　`3`
- L137　`4\sqrt{n} \cdot t^2`　`d_t(p^a) \le t`　`a \ge 1`　`t \le 1`
- L163　`P_n(z)`　`\Gamma(z+1)^{-2}`　`\mathfrak{S}_z(n)`　`n`　`z = 0`
- L175　`1 - \lambda(m)\lambda(n-m)`　`t`　`\widetilde{D}_{-t}(n)`　`e^{-1/2}`
- L185　`k = \omega(m) + \omega(n-m)`　`Q(k) = 3 - k + (-1)^k`　`\alpha = 1`　`k = 2`
- L189　`3S_t(n) - t S_t'(n) + S_{-t}(n)`　`u = 2t\log\log n`　`f(u) = (1-u)e^u + e^{-u}`　`u=1`　`0.368`　`u \approx 1.139`
- L211　`\tau_k^*(m)`　`T_{j,k}(n)`　`\tau_j^*`　`\tau_k^*`　`T_{1,1}(n)`　`T_{1,2}(n)`
- L223　`2 \|\mathbf{p}_+\|_2^2 - \pi(n-1)`
- L251　`\Phi_n(t) = \widetilde{D}_t(n) / t^3`　`c_k(n)`　`k \ge 3`　`\Phi_n(t)`
- L259　`t_2 = \frac{1}{2\log\log n}`　`t_1 = \frac{\varepsilon}{\log\log n}`　`\varepsilon`　`t_1`　`2\varepsilon`　`\varepsilon`　`t_1`
- L263　`t^4`　`t^3`　`\bar{E}_n(t) < 4`　`n = p + P_2`
- L269　`d_t * d_{1-t} = d_1 \equiv \mathbf{1}`　`m \ge 1`　`d_t`　`d_{1-t}`　`t \in (0, 1)`
- L275　`M_n`　`M_{a,b} = \Lambda(a)\Lambda(b)\mathbf{1}_{a+b=n}`　`U`　`1+\lambda`　`1-\lambda(m)\lambda(n-m)`
- L289　`\beta_n(m; p^k)`　`p`　`n/2 < p < n`　`n - p < m < p`
- L295　`O\left(\frac{\log n}{\log\log n}\right)`　`[1, 2]`　`0`　`n^{o(1)}`
- L301　`n^{0.2 + o(1)}`　`O(n^{1 - \delta + o(1)})`
- L303　`\mathfrak{S}(n) \frac{n}{(\log n)^2}`　`t = 1`　`S_t(n) - S_{-t}(n)`

## NW10 · 379854af-923c-4abb-b655-1f519e625d1e · step 1

- L55　`a_1 b_1 + a_2 b_2 = n`
- L77　`(1 - \log 2)^2`
- L79　`1 - \log 2`
- L83　`C(n) = \sum_{p_1p_2 + p_3p_4 = n} 1`　`ad + bc = n`　`\mathrm{GL}_2`
- L107　`p_1 + p_2 = n`　`p_1 / p_2 \equiv -1 \pmod n`　`n`　`L^2`　`\mathbb{Z}/n\mathbb{Z}`
- L113　`\frac{n^2}{\varphi(n)}`
- L115　`2n`　`\mathfrak{S}(n)n \approx 1.3203n`　`-0.68n`
- L117　`L^2`　`\sim n \log n`　`\left(\mathfrak{S}(n) - \frac{n}{\varphi(n)}\right)n`
- L127　`+2\log 2 \approx +1.3863`
- L131　`f_U(m) = 2\mathbf{1}_U(m) \log m`　`R_U^*(n)`　`L^2`　`L`
- L165　`\pi \cot(\pi z)`　`\pi / \cosh(\pi t)`
- L167　`\pi / \cosh(\pi t)`　`1 / (x+y)`
- L169　`-\log 2 \approx -0.6931`
- L175　`n^{i(\gamma_1 - \gamma_2)}`　`\log n`　`L`
- L233　`D_2(n;w)`
- L247　`w(x)`　`(0, 1/2)`　`w(x)w(1-x)`　`\phi`　`(0, 1/2)`
- L251　`w_-(x) = \phi(x) - \phi(1-x)`　`(0, 1/2)`
- L253　`1/(x+y)`
- L255　`+0.1699`　`1.15`
- L259　`D_2(n; w_-)`　`L`　`L`
- L263　`a_1 d_1 \equiv \pm a_2 d_2 \pmod n`
- L267　`a_2 d_1 + a_1 d_2 \equiv 0 \pmod n`
- L269　`\varepsilon(\chi)\varepsilon(\overline{\chi}) = 1`　`L`
- L271　`\mathcal{X}_0\mathcal{X}_0 - \mathcal{X}_1\mathcal{X}_1`　`-\cos(\frac{\pi(s_1+s_2)}{2})`
- L277　`n`　`s_1 + s_2 = 1`
- L285　`1 - \frac{1}{(p-1)^2}`

## NW10 · 379854af-923c-4abb-b655-1f519e625d1e · step 3

- L13　`O(N^{1/4})`　`\Delta(m) = 2\mathbf{1}_U(m) - \mathbf{1}_{\mathcal{P}}(m)`　`\Delta(n-p) = -\Delta(p)`　`U`
- L27　`\widehat{\Delta}(\alpha) = -e(n\alpha)\overline{\widehat{\Delta}(\alpha)}`
- L57　`T_\lambda(\mu)`　`s=1`　`\zeta(s)/\zeta(2s)`　`T_\lambda(1)`　`\Lambda(m)`　`(\lambda\Lambda)(m)`　`O(\sqrt{n})`
- L59　`R(n) = R_\lambda(n) + O(\sqrt{n}\log^2 n)`　`\mu`　`\mu^2`　`O(\sqrt{n})`
- L63　`p+q=n`　`a^2+b^2+c^2+d^2=n`　`\mathbb{Z}[i]`
- L71　`(1+\lambda)\Lambda_R`　`\sum \log m \cdot \log(n-m)`　`d_1 u + d_2 v = n`
- L75　`u, v`　`\mathcal{G}_n(s_1, s_2)`
- L93　`C_n(k)`　`C_n(1)`　`R(n)`　`s = 0`
- L99　`k=1`　`k=2`　`\log 2`　`n`　`T = O(1)`　`R(n)`　`n \to \infty`
- L111　`S(\alpha) = L_n(\alpha) - \sum S(u\alpha; n/u)`
- L113　`S(\alpha; n) + \sum S(u\alpha; n/u) = L_n(\alpha)`　`U`　`L^2`　`n \log n`
- L121　`T_u F(\alpha; x) = F(u\alpha; x/u)`
- L131　`\tau(v)`　`\Lambda * \tau = \frac{1}{2}\tau \log`　`\sum \Lambda(d) \tau(n-d) \log(n-d)`
- L135　`\tau_z(v)`　`\Phi_n(z) = \sum_{v=1}^{n-1} \tau_z(v) r_n(v)`　`z`　`\log_2 n`　`R(n) = \Phi_n(0)`
- L149　`\tau_z(v) = \prod_{p^a \| v} \binom{z+a-1}{a}`　`z`　`r_n(v)`　`\Phi_n(z) = \sum c_j(n) z^j`
- L151　`c_0(n) = R(n) \ge 0`　`c_j(n)`
- L155　`\Phi_n(-1)`　`\tau_{-1}(v) = \mu(v)`　`\Lambda`　`\mu`　`\zeta(s)^{-1}`　`(\Lambda * \mu)(m) = -\mu(m)\log m`
- L183　`(\Lambda * \mu)(m) = -\mu(m)\log m`　`n \ge 2`　`v=1`　`R(n)`　`\mu(v)`　`V = n^\theta`
- L191　`\sum g(v) r_n(v) = \sum \Lambda(d) (\Lambda * g)(n-d)`　`g(v) = \lambda(v)`　`L`
- L193　`g(v) = \frac{1 + \lambda(v)}{2}`　`g(1) = 1`　`g(v) \le 0`　`v \ge 2`
- L199　`G(s) = 1 - \sum_{v \ge 2} a(v)v^{-s}`　`-\frac{\zeta'}{\zeta}(s)G(s)`　`G(s)`　`\zeta(s)`　`\rho`　`G(1)`
- L203　`g = \mathbf{1} * f`　`g(1)=1`　`g(v) \le 0`　`v \ge 2`　`\Lambda * g`　`\log * f`　`1 + \lambda(m)`　`f`　`n^{1-\varepsilon}`
- L251　`\boldsymbol{\mu}^T M_n \boldsymbol{\mu}`　`\mu(m)\log m \cdot \mu(n-m)\log(n-m)`
- L261　`w(b) = \mathbf{1}_{b \le Y}`　`g_Y(v) = (\mu * w)(v)`　`2 \le v \le Y`　`q < n/Y`
- L275　`b \le Y`　`a > Y/b`
- L285　`b`　`-\sum_{b \mid m} \mu(m/b)\log(m/b)`　`\Lambda(m)`
- L293　`k=2`　`X = \sqrt{n}`　`n`　`(1 - \zeta(s)M(s))^2`　`n`
- L301　`a \star a`　`a \star b`　`b \star b`　`\mu_{\le X}`　`\lambda`　`u, v = O(1)`　`\lambda(u)`　`a(m)`　`\sqrt{n}`
- L303　`a(m)`　`qr`　`q > \sqrt{n}`　`r < \sqrt{n}`　`\log q \sum_{d \mid r} \mu(d) + \Lambda(r)`　`a(m)`
- L313　`z = n^{1/3}`　`\theta = 1`　`N_1(n)`　`N_2(n)`
- L315　`\alpha \in [1/3, 1/2)`　`1 - \log 2`　`\theta \approx 0.8047`　`N_1(n)`
- L317　`s = 1/8`　`\theta \approx 0.8047`　`N_2(n)`　`q_1 q_2`　`2\log 2`

## T3N · eb496e2d-03b9-41bd-a91e-842b381cc2eb · step 1

- L17　`\eta = 2\log L / \log z`　`z^{-\eta} = L^{-2}`　`L \to \infty`　`C > 1`　`L`
- L25　`X^{1/2 + \eta}`　`\eta = C \log L / \log z`　`\exp(O(L^{1/5} \log L))`　`X^{1/2 + o(1)}`　`X`
- L29　`N L^{1/10}`　`L`　`L^2`　`z`　`N`　`T_z`
- L49　`c = 1 + \chi`　`\nu_c = \mu^2 - c(\mu^2 - \mu)`　`\nu_c(p)`　`U`　`\mu\chi`　`\mu^2\chi`
- L61　`R_z(m)\mu(N-m)R_z(N-m)`　`m`
- L83　`s=1`　`\exp(-c u \log u)`
- L101　`B_{0,z}`　`k = \omega(r)`　`W_k(N)`　`W_1(N)`　`M`　`k`　`\log u`
- L103　`\sum (-1)^k W_k(N)`　`M L^{1/5}`
- L105　`\sum (-1)^k c_k(u)`　`u^{-u}`　`k \ge 2`
- L171　`w(N - p_1 m) w(N - p_2 m)`
- L175　`b = a \cdot h`　`w(N - a_1 h) w(N - a_2 h)`
- L197　`u`　`v`　`\gamma_{j,z}(N - uv)`　`u`　`v`
- L201　`uv + db = N`　`u`　`v`　`d`　`b`
- L207　`D = z^{10 \log L} = N^{o(1)}`　`z`　`R_z(d)`　`D`　`L^1`
- L215　`R_z(b)`　`g \le D = N^{o(1)}`
- L219　`g \le D`　`(\log z)^2 \asymp L^{8/5}`　`L^{1/2-\varepsilon}`
- L237　`q = n m_1`　`N^{4/7}`　`\mu(r)R_z(r)`　`z`　`N^{o(1)}`
- L239　`N^{4/7}`　`N^{1/2}`　`K=2`　`\mu * \mu`
- L257　`c_U(u) = -\sum_{a|u, a > U} \mu(a)`　`u \le U`　`\sum_{u \le X} |c_U(u)|`　`L^1`　`\log N`　`K=3`　`K=4`
- L261　`\log r = \sum_{p|r} \log p`　`m + bp = N`　`z`
- L289　`z`　`P_N(y) = \sum_{k=1}^K W_k(N) y^k`　`K = \lfloor 2.86 L^{1/5} \rfloor`　`W_k(N) \ge 0`　`P_N(-1) = 2 B_{0,z}`　`u^{y-1}/\Gamma(y)`　`y = -1`　`\Gamma(y)`
- L291　`P_N^{\mathrm{HA2}}(y) = P_N^{\mathrm{true}}(y) + P_N^{\mathrm{true}}(-y)`　`y = -1`　`\operatorname{Re}(y) < 0`
- L293　`[0, 1]`　`y = 1/2`　`K`
- L295　`z`　`K \asymp L^{1/5}`
- L299　`[-1, 1]`　`z`
- L301　`y \in (1, 2)`　`s = 1`　`y = 1`

## T3N1 · bba0e754-6b19-494e-84b9-671426d79412 · step 1

- L49　`\mathbb{E}_{\text{HA2}}[\mu(r)] = +1`　`p \mid r`　`b \in (N/(2p), N/p)`　`\mu(b) = -1`　`d \le N^\varepsilon`
- L61　`(u \psi_\mu(u))' = -\psi_\mu(u-1)`　`u > 2`　`u \psi_\mu(u) = -1`　`u \in (1, 2)`　`u \psi_\mu(u) = -1 + \log(u-1)`　`u \in (2, 3)`　`\psi_\mu(u)`　`u \to \infty`
- L63　`s G'(s) - e^{-s} G(s) = e^{-s}`　`G(s) = -1 + \exp\left(-\int_s^\infty \frac{e^{-t}}{t} dt\right)`
- L91　`\log 2`
- L119　`L^{-1/5}`　`L^{-7/5}`　`\log 2`
- L127　`N - v_1 u`　`N - v_2 u`　`v_1 = v_2`　`U \sqrt{V / \log z}`　`U \sim N^{1/2}`　`V \sim N^{1/2}`　`N^{3/4}`　`M = N/L`
- L129　`v_1 \ne v_2`　`r_2 = \frac{v_2}{v_1} r_1 - \frac{v_2 - v_1}{v_1} N`
- L139　`L^2`　`\|\alpha\|_2^2 \approx U`　`\|\beta\|_2^2 \approx V L`　`\tau(u)`　`U^2 V^2 / (\log z)^2`　`\beta(v) = 1`　`\log u`
- L159　`I_{\text{II}}`　`\alpha`　`k-1`　`\tau_{k-1}`　`\|\alpha\|_2^2`　`U L^{O(1)}`　`L^{-A}`
- L163　`m`　`C(v_1, v_2)`　`v_2 r_1 - v_1 r_2 = h N`　`h`　`h`
- L165　`L_1(u) = N - v_1 u`　`L_2(u) = N - v_2 u`　`(v_2 - v_1)N`　`p`　`v_2 - v_1`　`L_1(u)`　`L_2(u)`　`f_z(p)^2 = +1`　`n = pm`
- L189　`p > N/2`　`O(L^{-1/5})`　`\bigoplus Z_p = 0`　`\log 2`　`\log 2`　`\log L`
- L211　`X_d^{(3)}`　`Y_d^{(2)}`　`\mu(dq_1q_2q_3) = -\mu(d)`　`\mu(dq_1q_2) = +\mu(d)`　`d`
- L227　`K_f(u,v) = f_z(N - uv)`　`U \times V`　`K_+`　`\sigma_1(K_+)`　`\sqrt{UV} / \log z`
- L229　`N / \log z`　`\rho_+`　`O(\log L)`
- L239　`1/U + 1/V`　`U, V \ge N^{1/3}`　`d \le N^{1/3}`　`N L^{-A}`
- L245　`\mathcal{C}_4(f_z; U, V)`　`N - uv`　`U^2 V^2`
- L247　`r_{11} r_{22} - r_{12} r_{21} = -N(u_1 - u_2)(v_1 - v_2)`　`N`　`O(N^2/z)`　`K_{f_z}(u, v) = f_z(N - uv)`
- L257　`(N-v_1 u)(N-v_2 u)`　`S_2(\rho_{f_z}) \ge C \log L`
- L261　`1.6 \log L`　`2.4 \log L`　`4.4 \log L`　`0.5 L`
- L264　`K = \Omega(r)`　`\frac{1}{5}\log L`　`\frac{1}{2} \log(\frac{2\pi e}{5} \log L)`
- L266　`1`　`\log 2`
- L268　`\mathbb{E}[\mu(r)]`　`\omega(r)`　`L^{2/5}`
- L276　`p + db = N`　`r`
- L278　`j \ge 1`　`d > z`
- L280　`\log L`　`0.35 L^{4/5}`
- L282　`\sum_{r \in \mathcal{R}_z} \widetilde{w}(N - r) r^{-it}`　`r_1 r_4 = r_2 r_3`
- L286　`+1`　`r_1 r_4 = r_2 r_3`　`D=1`　`D=N`　`z < D < N/z`
- L288　`X = \mu(D)`　`Y = \mu(B)`　`X = Y`　`X`　`Y`
- L292　`\mathbb{E}[\mu(D)\mu(B)]`
- L294　`\chi^2`　`A_j(b)`
- L296　`D_{\chi^2}(\Pi_B^{(j)} \| \bar{\Pi}_B^{(j)})`　`O(L^{-4/5})`　`\Theta(1)`

## T3N2 · 07ddb512-a298-4d40-8e50-a379cc5aee6d · step 1

- L25　`(u \omega_\mu(u))' = -\omega_\mu(u-1)`
- L39　`\exp(O(z^{-\epsilon} \log(q(|t|+2)) / \epsilon))`　`o(1)`
- L41　`S(\alpha)^3`　`S(\alpha)^2`　`N`
- L45　`\Delta(\alpha)`　`\chi_U(N-p) = -\chi_U(p)`
- L57　`p_3 = p_4`　`P/\log P`　`c(p)`
- L67　`r = N - m`　`r = p_1 + p_2 + p_3`
- L71　`O(N^{3/4+\epsilon})`　`W_3(r) = 1 + O(N^{-1/4+\epsilon})`
- L83　`r = N - db`　`p_1`　`p_2`　`N - db`　`db - (p_1 + p_2)`
- L97　`N^{3/4} L^2`　`N^{5/4} H^{1/2} L^3`　`N H`　`H \gg N^{1/2} L^6`
- L99　`H \gg N^{1/2} L^8`　`N+2p`　`N`
- L121　`\nu_c(r) = \mu(r) - \chi(r)(\mu^2(r)-\mu(r))`　`N`　`1/\zeta(s)`　`D_z`
- L137　`L^2`　`N^{5/2} L^5`　`N'`　`O(N^{1/2} L^7)`
- L145　`q`　`qm + qr = qN`　`N`
- L149　`B_{0,z}(N)`　`q' = q`　`Q`　`(q \neq q')`　`Q^2`
- L151　`Q`　`q' m + r' = q N`　`Q`　`c(q)`　`L^2`
- L155　`c(q)`　`Q`　`L^2`　`Q^{3/2}`　`Q^1`
- L165　`Q M / \log Q`　`o(1)`　`f_2(n) = \sum_{mq = n} w(m) w(q)`
- L171　`m + d(b - p_3) = N`
- L209　`(w * t * h)(M)`　`(w * t)(N)`
- L221　`H (\log H) M`　`L^2`　`L^2`　`B_{j,z}(N)`　`M L^{1.1}`
- L239　`Q^{7/4} N^{5/4} L^3`　`Q \cdot M`
- L249　`N^{1/2}`　`H = N^{1/2}L^7`　`H = L^3`　`h \le L^3`　`h=0`　`B_{0,z}(N)`
- L251　`N^{5/4} H^{1/2} L^{5/2}`　`N+h`　`m + db = N`　`N`　`H = L^3`　`h=0`
- L253　`q N`　`\Lambda * \Lambda + \Lambda \log = \mu * \log^2`　`q \mid n`　`Q N / L`　`Q N^{1/2} L`　`q \mid n`　`o(Q N / L)`　`Q^2 N`
- L259　`G(\alpha) = \sum_{k \le \log_2 N} e(\alpha 2^k)`　`N`　`L^\infty`　`G(\alpha)^s`　`N^{-\delta}`
- L275　`q \le Q_0 = L^C \ll z`　`q`　`-2(\log q) B_{j,z}(N)`　`z`
- L277　`q \sim Q_0`　`N^{1/2}`　`\theta`

## T3N3 · b770465d-c3fc-4021-8e5c-64b5e93f0d78 · step 1

- L35　`z_0 = \exp(0.35 L^{4/5})`　`z_0`　`z_{\text{HA2}}`　`\mu(r) = +1`
- L47　`r_1 r_2 = r_3 r_4`　`(N/2, N)`
- L49　`r_1 = d_1 b`　`r_2 = d_2 b`
- L51　`\mu(d_1) = -\mu(d_2)`
- L127　`L^{-1/5}`　`\Omega(r) \le K \asymp L^{1/5}`
- L137　`\mu_z * \mathbf{1}_z = \delta_1`　`x / \log z`
- L143　`\mu_z(b)`　`-M_z^2 * \mathbf{1}_z`
- L145　`d = d_0 m_1 m_2`　`uv + (d_0 m_1 m_2)b = N`　`\sum \alpha(u)\beta(v)\mathbf{1}_z(w_0)`
- L171　`N^{1/4-\varepsilon}`
- L173　`q \cdot s \le N^{1/2 - \varepsilon}`　`r = ac`　`b = ac`　`D \le N^{1/2-h}`
- L175　`q \cdot s`　`N^{1/2 - \varepsilon/2}`　`O_A(N L^{-A})`
- L177　`u v + d a c = N`
- L195　`u v + a c = N`　`L`　`u \sim U`
- L207　`\sum \alpha(u)\beta(v)\gamma(a)\delta(c) \asymp N`　`uv + ac = N`　`\sum \lambda(m)\lambda(N-m)`　`N^{1/2}`　`(u, a)`　`O(1)`
- L215　`A = \{N - p : P^-(N-p) > z\}`　`r = d b \in A`
- L241　`j = 0`　`b = r`　`j \ge 1`　`r = db`　`z \le 2^j \le N^{1/2-h}`　`A = \{N - p : P^-(N-p) > z\}`
- L245　`(ga, hb, gb, ha) \in A^4`　`N^2 L^{-31/5}`　`L^{-13/5}`　`|A|^2 \asymp N^2 L^{-18/5}`
- L257　`U^2`　`\Delta_{\text{HA2}}(r) = b_r \mu(r) R_{z_1}(r)`　`\widehat{\Delta_{\text{HA2}}}(0)`　`\widehat{\Delta_{\text{HA2}}}(\alpha)`
- L271　`X \cdot Y`　`N - (Z \cdot W)`
- L273　`m^{it}(N-m)^{is}`　`N L^2`　`q \mid N`　`\psi = \bar\chi`　`N`
- L287　`\mathcal{I}(\alpha, \beta; \gamma, \delta) = \sum_{uv + ac = N} \alpha(u)\beta(v)\gamma(a)\delta(c)`　`u`　`u(v_1 - v_2) = a_2 c_2 - a_1 c_1`　`\alpha, \beta, \gamma, \delta`　`\mathbb{Z}`
- L292　`uv + ac = N`　`L^{-O(1)}`
- L294　`uv + dac = N`　`N^{1/2-\varepsilon}`
- L296　`uv + dac = N`　`U A_0 \le N^{1-\delta}`　`t`　`T = N / (U A_0) \ge N^\delta`
- L306　`uv + dac = N`　`\Omega(r) \le L^{1/5}`
- L318　`\mathcal{O}_{2m}(A_0, K_0)`　`\mathfrak{S}_2(d a_1, d a_2; N)`　`a_1 - a_2`　`\gamma(a_1)\overline{\gamma(a_2)}`
- L320　`\Omega`　`A = \bigsqcup_{k=1}^K A_k`　`A_2`　`O_{2,z} \approx 0.386 M`　`\sum_{k \text{ even}} O_{k,z} \approx \frac12 M`
- L326　`SL_2(\mathbb{Z})`　`u v + a' c = N`　`N`
- L336　`U`　`L^{-8/5}`
- L342　`w_0 = L^2`　`w_0 = N^{\varepsilon_0}`　`\sum_{p > w_0} \frac{1}{(p-2)^3} \asymp \frac{1}{L^4 \log L}`
- L344　`1/4`　`L^{-1} (\log L)^{-1/4}`　`L^{-2/5 - \varepsilon}`
