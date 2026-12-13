# 先固定小因子颜色的逐中心下界

仍采用任务书允许的 Dirichlet GRH。每个 $N$ 都是单独固定的充分大偶数。记
$$x=\sqrt N,\quad L=\log N,\quad H=\log L,\quad K=\lceil x/L\rceil,\quad U=\lfloor N^{1/4}\rfloor.$$
用 jlgb_factor_tail.md 中的真实无权因子图。各顶点为 $2,\ldots,N-1$，边为 $r<s$ 且 $N-rs$ 是素数，边数记 $E$。令 $\mu=E/K$，这是参照量。这里把 $2,\ldots,U$ 依次固定为第 $1,\ldots,U-1$ 色，其他点仍独立均匀地从 $K$ 色选择。因此 $\mu$ 与此分布下的同色边数期望相差 $O(U^2/K)$。对每个素数 $p\le N-2$，无非平凡分解的 $N-p$ 计 1 次，其他 $N-p$ 按非平凡异因子分解中同色的次数计数。记总计数为 $Z$，失败概率为 $q=\Pr(Z=0)$，有序真配对数为 $R$。

## 1. 逐点结论

对 $s>x$ 令 $d_s=\#\{2\le r\le U:N-rs\text{ 是素数}\}$，并令
$$E_*=\sum_{s>x}d_s,\quad B=\sum_{s>x}-\log(1-d_s/K),\quad
\kappa_N=\frac{\varphi(N)}{N}\prod_{\ell\ {\rm prime},\ \ell\nmid N}(1+1/(\ell(\ell-1))).$$
对每个中心都有
$$\begin{aligned}
 E&=\tfrac12\kappa_N N+O(NH/L),\qquad E_*=\tfrac14\kappa_N N+O(NH/L),\\
 B&=\mu/2+O(xH),\qquad 1/H\ll\kappa_N\ll1,\\
 q&\le e^{-B},\\
 R&\ge\frac{-\log\mathbb E\exp(-\lambda Z)-B-CxH^2}{\lambda}\qquad(\lambda>0).
\end{aligned}\tag{1}$$
常数绝对。对于无同色边事件 $\mathcal P$，更精确地有
$$e^{-B-CxH^2}\le\Pr(\mathcal P)\le e^{-B}.\tag{2}$$

**未证条件 (T')** 为每个充分大的偶数满足
$$q\le\exp(-\mu/2-xH^3).\tag{T'}$$
也可用 $(-\log q-\mu/2)/(xH^2)\to+\infty$，约定 $-\log0=+\infty$。若 (T') 成立，对每个充分大的偶数，
$$R\ge1-O(1/H)>0.$$
这里 $xH^3/\mu\ll H^4/L=o(1)$，所以 (1) 证明的指数与要求的指数有相同的首项。首项可精确约掉，关于剩余项仍有实质问题。下文明确说明其含义。

## 2. 计算首项

设 $D=x/L^7$。先说明所用的等差数列误差。在 jlgb_theorem.md 第 2 节对 $-L'/L$ 的证明中，把圆盘半径改为 $1.5-1/(2L)$。在半径 $1.5-3/(4L)$ 的圆盘内，Schwarz 引理给解析对数减去中心值的界 $O(L\log(2q_0(2+|t|)))$，其中 $q_0$ 指模数。再在半径 $1.5-1/L$ 内用 Cauchy 估计，导数界增加 $O(L)$ 倍。取半整数端点 $w\in[4,N+1]$、高度 $T=N^3$，竖线移至 $1/2+1/L$。新线上的积分至多为
$$O(w^{1/2+1/L} L^3\log(2T))=O(xL^4),$$
水平段和截断代价更小。扣除素数幂、分部求和，对任意 $q_0\le N$、$(b,q_0)=1$、$2\le w\le N$ 得
$$\pi(w;q_0,b)=\operatorname{li}_2(w)/\varphi(q_0)+O(xL^4),\qquad \operatorname{li}_2(w)=\int_2^w\frac{dt}{\log t}.$$

令 $S(y)=\sum_{r\le y,(r,N)=1}1/\varphi(r)$。对 $y=U,D$ 有
$$S(y)=\kappa_N\log y+O(H).\tag{3}$$
事实上 $r/\varphi(r)=\sum_{d\mid r}\mu_{\rm Mob}^2(d)/\varphi(d)$。故将 $r=dk$ 展开，内和为
$$\sum_{\substack{k\le t\\(k,N)=1}}\frac1k=\frac{\varphi(N)}N
\left(\log t+\gamma+\sum_{\ell\mid N,\ \ell\ {\rm prime}}\frac{\log\ell}{\ell-1}\right)
+O(\tau(N)/t),\qquad t=y/d.$$
由容斥及调和和的带余项展开即得，商小于 1 的项也满足相应误差。括号中的素数和为 $O(H)$，在 $L^2$ 分段，小端按 jlgb_theorem.md 第 3 节求和，大端用 $\sum_{\ell\mid N}\log\ell\le L$。对 $d\le\sqrt y$，$\tau(N)/t\ll_\epsilon N^\epsilon/\sqrt y$，可取 $\epsilon=1/100$。对更大 $d$ 直接用调和上界。因 $\varphi(d)\gg\sqrt d$（逐素数幂相乘），$\sum_{d>\sqrt y}1/(d\varphi(d))\ll y^{-1/4}$，且全和加权 $\log d$ 仍收敛。展开欧拉积便得 (3)。$\varphi(N)/N\gg1/H$ 同样在 $L^2$ 分段。

当 $(r,N)>1$，$N-rs$ 若为素数就只能等于该最大公约数，因此每个 $r$ 至多给一条边。其余 $2\le r\le D$，边数恰为 $\pi(N-r(r+1);r,N)$。把积分的端点换为 $N$，误差总和 $O(D^2 S(D)/L)$。所有等差数列误差合计 $O(N/L^3)$。大于 $D$ 而至多 $x$ 的 $r$ 用 jlgb_factor_tail.md 第 2 节的上界筛，代价
$$\ll \frac NL\sum_{D<r\le x}\frac1{\varphi(r)}+xN^{0.3}\ll NH/L.$$
最后的调和差用 $r=dk$ 展开，内和 $\sum_{D/d<k\le x/d}1/k\le 1+\log(x/D)$。由此
$$E=\operatorname{li}_2(N)(S(D)-1)+O(NH/L).$$
同理 $E_*=\operatorname{li}_2(N)(S(U)-1)+O(NH/L)$，此处排除 $s\le x$ 只损失 $O(Ux)$。因为 $\operatorname{li}_2(N)=N/L+O(N/L^2)$，代入 (3) 即得两式。利用 $0\le d_s\le U=o(K)$，
$$B=E_*/K+O(E_* U/K^2)=\mu/2+O(xH).$$

## 3. 条件概率的下界

令 $\mathcal A$ 是所有 $r\le U,\ s>x$ 的边异色。因小端颜色已各不相同，不同 $s$ 的条件独立，
$$\Pr(\mathcal A)=\prod_{s>x}(1-d_s/K)=e^{-B}.$$
其上 $s>x$ 的颜色仍相互独立，各在剩下的 $K-d_s$ 色中均匀选取，$U<r\le x$ 的点分布完全不受影响。由 $Z=R+\#\{\text{同色边}\}$ 得 $q\le e^{-B}$。

取 $t_j=x2^{-j}>U$，顶点块为 $(t_j/2,t_j]\cap(U,x]$。各块另配 $k_j=\lceil C_1t_j H^2/L^2\rceil$ 色，互不相交且避开小端颜色。因为 $\sum k_j\ll xH^2/L^2=o(K)$，足够分配。各块均有 $\log t_j\ge L/4$。由 jlgb_factor_tail.md 第 3 节中 (3) 以及该处证明，$Y=t_j^{1/1000}$，对 $2\le v\le Y$，未被 $\ell\mid N-r^2,\ \ell\le v$ 的小素数覆盖的点数 $\ll t_j H/\log v$，$v=Y$ 时其诱导图最大度 $\ll t_j H^2/L^2$。取 $C_1$ 为足够大的绝对常数，后者至多 $k_j/4$。

对有小素因子的点，按最小素因子 $\ell$ 和 $r\bmod\ell$ 分组，同组无边。每组专用 $\lfloor k_j/(16\ell^2)\rfloor\ge k_j/(32\ell^2)$ 色。其余点在余下至少 $k_j/2$ 色中贪心选择，任一步至少 $k_j/4$ 种选择。中段所需概率的负对数至多
$$\ll\sum_{j:t_j>U}\left(t_j\log(32K/k_j)+t_j+t_jH\int_2^Y\frac{dv}{v\log v}\right)\ll xH^2.$$
这里 $Y$ 依赖于 $j$，用到 $\log(32K/k_j)\ll 1+j+H$ 以及 $\sum(j+1)t_j\ll x$。

对 $s>x$，若有可能相邻的中段点落在第 $j$ 块，则 $s<2N/t_j$，把该块所有颜色禁用。对每个 $s$ 新禁用的 $b_s$ 色至多为 $\sum k_j=o(K)$。将额外代价按块求和，
$$\sum_{s>x}-\log(1-b_s/(K-d_s))
 \ll\frac1K\sum_j k_j\,2N/t_j
 \ll \frac{NH^2}{KL}=O(xH^2).$$
两大端之间无边，证得 (2)。保留 $\mathcal P$ 对拉普拉斯变换的贡献即得 (1) 最后一行。

## 4. 条件的精确作用

令 $\lambda=xH^3/2$。在 (T') 下有
$$\Pr(Z=0\mid\mathcal A)=e^B q\le e^{-xH^3+O(xH)}\le e^{-\lambda}.$$
所以
$$e^{-CxH^2-\lambda R}\le\mathbb E(e^{-\lambda Z}\mid\mathcal A)\le 2e^{-\lambda}.$$
左端来自 (2)，右端用 $Z$ 非负整数。得到 $R\ge1-(CxH^2+\log2)/\lambda$。这里没有例外集。

对一般的补数集合，(T') 严格弱于含素数。取 jlgb_factor_tail.md 第 4 节的纯合数集合 $\mathcal B_0\cup\mathcal B_1$。用该集合的 $\mu_{\mathcal B}=E_{\mathcal B}/K$。$\mathcal B_1$ 对应的边都是 $r\le N^{1/5}<U,\ s>x$ 的边，故失败概率至多 $e^{-E_1/K}$，同时可给全部小于等于 $a^2$ 的点互异颜色及余下点一种新颜色，失败概率严格为正。$E_1\asymp N$ 且 $E_{\mathcal B}=E_1+o(N)$，所以该集合满足 (T')。对于真正的补数集合，由 (2) 以及 (1) 的首项已经知道，(T') 在同一 GRH 背景下与最终存在性互推。一般集合的严格分离不能证明两条真实整数命题逻辑上严格分离。

与 jlgb_factor_tail.md 第 4 节相同，影子检验为 $\sum u(n)(f(N-n)+B_c(N-n))\le0$ 的概率，其中 $B_c$ 是真实无权的同色非平凡异因子分解数，$u$ 支撑在真正素数上。若配对质量为零，$\mathcal P$ 上必失败。由 (2) 失败概率至少 $e^{-B-CxH^2}>e^{-\mu/2-xH^3}$，对真图固定参照量。这一判断覆盖删点、积性权、只在合数端改动的符号权和逐行抹去真配对质量的权。没有声称所有保留目标正质量的影子也必须失败。

## 5. 有限计算

jlgb_factor_tail.py 逐边计数。jlgb_factor_tail.csv 的 E_star 和 B_N 分别记录 $E_*,B$，B_over_mu 是 $B/\mu$。小中心另按每个 $s$ 直接核对。$N=67108864$ 时 $K=455,U=90,E=20200968,E_*=9834556$，$B=21709.22186$，$\mu/2=22198.86593$。$N=9699690$ 时 $B/\mu=0.2641807$。12 个测试中心都找到了固定前 $U-1$ 色的无同色边染色。首项的有限比值不等同于 (T') 的验证。
