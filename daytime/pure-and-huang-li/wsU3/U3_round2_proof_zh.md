# Ji-Lab U3 第二轮　以合数补数的分布推导逐中心下界

## 0　范围和结论

按任务书把 Dirichlet L 函数的 GRH 作为可用前提。文中的“已证”均在这个背景中。以下是独立推导，没有证明逐个中心的完整分布估计，也没有宣称二元哥德巴赫猜想已解决。

第一轮的置换及中位数判据不再使用。本轮两项输入分别是素数对大素因子合数的分布，以及沿乘法分解的 Möbius 相关。它们可独立研究，尤其是二者的**任意等差数列平均版**在下文给出证明。全称假设不从候选子表反例获得逻辑地位。这里按用户第二轮允许的“证明 H 的部分情形”交付。

令 \(X=2^j\)，\(X/2<N\le X\)，\(N\) 偶，\(L=\log X\)，\(\ell=\log L\)，均为自然对数。\(P\) 是素数指标，\(\vartheta(n)=P(n)\log n\)（非正整数上置零），\(R(N)=\sum_{p<N}P(N-p)\) 计有序对。令
\[
 \mathfrak S(N)=2\prod_{p>2}\left(1-\frac1{(p-1)^2}\right)
                 \prod_{2<p\mid N}\frac{p-1}{p-2},
 \quad M_N=\frac{\mathfrak S(N)N}{L^2}.
\]
\(P^-(m),P^+(m)\) 表示最小、最大素因子，\(\Omega\) 含重数，\(\omega\) 不含重数。约定 \(P^-(1)=\infty,\ P^+(1)=1\)。常数可依赖下标和固定的光滑函数。\(X^\varepsilon\) 式每次均对任意固定 \(\varepsilon>0\) 成立，可在有限次运算前取更小的指数。

**主结果概览。** 最推荐第 8 节的素数模数与粗商版本 A′。它的充分条件 (23) 及部分证明 (28) 可单独核验。影子上的失效由 (26)、(27) 定量给出。

1. 只看 \(N-p\) 为两个或三个大素数乘积的情形。用真正的素数分布计算第 1 节的 \(\mathcal D_{23}\)。若 \(\mathcal D_{23}\le 0.10\,M_N L\)，则 \(R(N)\ge0.04M_N\)。在任何位于该二进段、项数为 \(H\) 的等差数列中，满足该输入的偶数以外至多有 \(O_\varepsilon(X^\varepsilon\sqrt H)\) 项。
2. 附加的分布问题只含 \(N-p=bd\) 的真分解，\(b,d>1\)。第 5 节的 \(\mathcal E\) 若小于 \(0.9\mathfrak S(N)N/\log N\)，则 \(R(N)\ge(0.1-o(1))M_N\)。即使要求各 \(b\) 分别取绝对值，也能证明任意等差数列平均版。第 6 节把输入范围进一步缩到有大素因子的 \(b\)。
3. 第 7 节给出对**每个** \(N\) 成立的 Möbius 区间和节省。由此还能把另一个充分条件的模数上限降到 \(\sqrt X\exp(-L^{0.07})\)。这项降界需要保留 \(b=1\) 的真实移位 Möbius 相关，不能与前两项的无素补数特性混用。

## 1　两个和三个大素因子的分布

取 \(z=X^{1/6}\)。对 \(k=2,3,4,5\)，令
\[
 \mathcal C_k=\{m\le X:\ P^-(m)\ge z,\ \Omega(m)=k\}.
\]
将 \(\mathcal C_k\) 按最小素因子所在的二进区间 \([2^i,2^{i+1})\) 分成 \(\mathcal C_{ki}\)。定义
\[
 D_{ki}(N)=\sum_{\substack{m<N\\m\in\mathcal C_{ki}}}
        \big(\vartheta(N-m)-\mathfrak S(N)\big),\qquad
 \mathcal D_{23}(N)=\sum_{k=2,3}\sum_i |D_{ki}(N)|.
 \tag{1}
\]
**输入 A**　对每个充分大的偶数要求 \(\mathcal D_{23}(N)\le0.10 M_N L\)。既没有 \(m\) 素数的行，也没有要求某个候选通过检验。每个分组都是一个可单独估计的仿射乘积问题，例如 \(p+qr=N\) 和 \(p+qrs=N\) 中最小的乘法因子受限。绝对值在每组的真实加法配对已经形成后才取。

### 1.1　粗合数的单边计数

固定 \(k\)。对 \(X/2<N\le X\) 一致有
\[
 |\mathcal C_k\cap[1,N)|=(A_k+o(1))N/L,\quad
 A_k=\frac1{k!}\int_{\substack{t_j\ge1/6\\\sum t_j=1}}
            \frac{dt_1\cdots dt_{k-1}}{t_1\cdots t_k}.
 \tag{2}
\]
这里 \(t_k=1-\sum_{j<k}t_j\)，不是欧氏表面测度。证明时可先用有序 \(k\) 元组，重复素数导致的误差 \(O_k(X\sum_{p\ge z}p^{-2})=O_k(X/z)\)。逐变量以 \(du/\log u\) 替换素数测度。固定其余变量乘积 \(v\)，一维误差由 GRH 至多 \(O(\sqrt{X/v}\,L^2)\)，有 \(v\le X/z\)，总误差 \(\ll_k X z^{-1/2}L^{O_k(1)}\)，混合连续变量也由同一调和积分控制。连续积分先把前 \(k-1\) 个变量写为 \(u_i=X^{t_i}\)，最后一个变量换成总乘积 \(m\)。其密度等于 \(1/L\) 乘 (2) 中把和 1 换成 \(\log m/L\) 的积分。积分一致有界，在 \(m\in[N/L^2,N]\) 上趋向 \(A_k\)，更小的 \(m\) 总贡献可略。

用最小素因子先积分可得
\[
 A_2=\log 5<1.610,\qquad
 A_3=\int_1^4\frac{\log t}{1+t}dt<0.684.
\]
后一个界也可用 \(\log 4\log 5-\frac12\log^2 4-\pi^2/12-\operatorname{Li}_2(-1/4)\) 的交错级数核对。设 \(c=6-k\)，\(x_i\ge0,\sum x_i=1\) 在单纯形上均匀，\(t_i=(1+cx_i)/6\)，则
\[
 A_k=\frac{6c^{k-1}}{k!(k-1)!}\,\mathbb E\prod_i(1+cx_i)^{-1}.
\]
对于 \(k=4\)，乘积的分母至少为 \(3+4e_2\)，其中 \(e_2=\sum_{i<j}x_ix_j\in[0,3/8]\)，均值 \(3/10\)。对凸函数 \(1/(3+4e_2)\) 用两端点的弦作上界，期望至多 \(11/45\)。对于 \(k=5\) 分母至少为 2。因此
\[
 A_4\le11/135,\qquad A_5\le1/960.
 \tag{3}
\]

### 1.2　独立的线性筛下界和切换上界

用一维 Rosser–Iwaniec 线性筛，筛素数集只含不整除 \(N\) 的素数，局部密度 \(1/(p-1)\)。因 \(N\) 偶，这不含 2。Mertens 公式给出统一的一维上界条件，删掉一些素因子只会使区间乘积上界变小。筛积
\[
 V_N(z)=\prod_{\substack{p<z\\p\nmid N}}(1-1/(p-1))
 =(1+o(1))\,6e^{-\gamma}\mathfrak S(N)/L.
\]
这里整除 \(N\) 且大于等于 \(z\) 的素数至多 6 个，遗漏因子为 \(1+O(1/z)\)。取水平 \(X^{0.499}\)，\(s=2.994\)。所用一般维数条件和上下筛见 [Matomäki 论文第 2 节 Lemma 2](https://users.utu.fi/ksmato/wp-content/uploads/sites/1432/2025/04/Goldbach_k2pl2p1.pdf#page=3)，一维函数在此范围的公式见 [Tao 讲义公式 (10)、(11)](https://terrytao.wordpress.com/2015/01/29/254a-supplement-5-the-linear-sieve-and-chens-theorem-optional/)。只使用标准线性筛定理的陈述及函数值，未用该讲义中有勘误的证明。

令 \(S\) 为 \(N-p\) 没有小于 \(z\) 的素因子的行数，\(T_k\) 为同一范围内 \(N-p\in\mathcal C_k\) 的行数。这里 \(p\) 遍历 \(z\le p\le N-z\) 的真素数。对 \((d,N)=1\) 使用 GRH 的算术级数素数定理，每个 \(d\) 误差 \(\ll X^{1/2}L^2\)。丢弃 \(p\mid N\) 的行至多 \(O(L)\) 个。对剩余行，\(N-p\) 与 \(N\) 互素，故筛出者确实没有小于 \(z\) 的素因子。筛下界为
\[
 S\ge (c_- -o(1)) M_N,\qquad
 c_-=\frac{2}{.499}\log(1.994)>2.766.
\]
接着对 \(m\in\mathcal C_k,\ m\le N-z,\ k=4,5\) 筛 \(N-m\)。一切 \(N-m\) 为不小于 \(z\) 的素数的行都能通过。用第 4 节式 (10) 的非主特征估计，本处筛模数的所有素因子小于 \(z\)，故 \((m,d)=1\) 自动成立。即便放宽模数范围，主特征去掉与 \(d\) 不互素的 \(m\) 至多 \(O(X\sum_{q\mid d,\ q\ge z,\ q\ {\rm prime}}1/q)\)，分母为 \(\phi(d)\)。求和总误差
\[
 \ll_\varepsilon X^{.999+\varepsilon}+X L^{O(1)}/z=o(X/L^2),
\]
其中取固定 \(\varepsilon<.001\)。因而相应的 \(T_k\) 至多为
\[
 T_k\le (c_+ A_k+o(1))M_N,\qquad c_+=2/.499<4.009.
\]
重复素因子已在 \(\Omega\) 中按重数计。对 \(k=2,3\)，\(p=N-m<X/L^4\) 至多 \(X/L^4\) 行，其他行 \(\log p\ge L-4\log L\)，由 (1) 得
\[
 T_2+T_3\le (A_2+A_3+o(1))M_N+
                  \mathcal D_{23}(N)/(L-4\log L).
\]

由于 \(m<N\le z^6\)，通过下筛的非素补数只可能有 2 至 5 个素因子。综合得到逐中心的下界
\[
 \boxed{\quad R(N)\ge (c_- -A_2-A_3-c_+(A_4+A_5)-o(1))M_N
                -\frac{\mathcal D_{23}(N)}{L-4\log L}.\quad}
 \tag{4}
\]
其中 \(2.766-2.294-4.009(11/135+1/960)-0.10>0.041\)，故输入 A 保证 \(R(N)\ge0.04M_N\) 对充分大的偶数成立。

这个充分条件即使只有总计数一侧的估计也有余量。仅要求 \(T_2+T_3\le2.41M_N\) 就有 \(R\ge0.02M_N\)。但本文以 (1) 的完整分组双侧分布为独立检验，并在第 4 节证明它的部分情形。


## 2　等差数列上的相关均方定理

本节不预设任何加法素数对的性质。所有证明都允许把其中一端换成任意有限序列。记 \(e(t)=\exp(2\pi i t)\)。令
\[
 \mathcal N=\{N_0+aj:0\le j<H\}\subset(X/2,X]
\]
为正整数公差的任意等差数列。当 \(H\ge2\) 时 \(aH\le X\)，单点可取 \(a=1\)。对支撑于 \([1,X]\) 的复序列 \(F\) 及 \(1\le U\le X\)，设
\[
 C_b(n;F,t)=\sum_{\substack{2\le d\le t\\bd\le X}}\mu(d)F(n-bd).
\]
可允许 \(d=1\)，或者同时限制 \(d\) 为奇数。令 \(\|F\|_2^2=\sum_m|F(m)|^2\)。

**定理一。** 对任意上述参数和任意固定 \(\varepsilon>0\)，
\[
 \boxed{\sum_{n\in\mathcal N}
     \left(\sum_{1\le b\le U}\sup_t|C_b(n;F,t)|\right)^2
 \ll_\varepsilon X^\varepsilon\|F\|_2^2 (HU+X\sqrt H).}
 \tag{5}
\]
若左侧改成 \(\sum_{n\in\mathcal N}\sum_{B\le b<2B}\sup_t|C_b(n;F,t)|^2\)，右边改成
\(X^\varepsilon\|F\|_2^2 (H+X\sqrt H/B)\)。
证明的核心是频率区间并集上的算子估计。对各 \(b\) 分别找最坏频率再求和会产生不必要的损失。

### 2.1　GRH 下的短 Dirichlet 多项式

对任意模 \(r\) 的特征 \(\chi\)，任意 \(k\ge1\) 以及任意实子区间 \(I\subset[Y,2Y]\)，有
\[
 \left|\sum_{\substack{n\in I\\(n,k)=1}}\mu(n)\chi(n)n^{it}\right|
 \ll_\epsilon Y^{1/2}\big(2rkY(2+|t|)\big)^\epsilon .
 \tag{6}
\]
这里 \(Y\ge1/2\)。可把互素条件并入模 \(rk\) 的非本原特征。推导如下。在 \(\sigma\ge1/2+\eta\)，对任意 \(\eta,\epsilon>0\)，GRH 给出
\[
 |1/L(\sigma+it,\chi)|\ll_{\eta,\epsilon}(2r(2+|t|))^\epsilon .
\]
只需 \(0<\eta<1/4\)。对非主特征取 \(G(s)=L(s,\chi)\)，主特征取 \(G=(s-1)L/(s+1)\)。在中心 \(2+it\)、半径 \(3/2-\eta/4\) 的圆盘内，\(G\) 无零且至多多项式增长。后者对非主特征由周期部分和及分部求和得出，对主特征由 \(\zeta\) 的求和公式及有限欧拉因子得出。在中心的对数一致有界。Borel–Carathéodory 在内半径 \(3/2-\eta/2\) 给 \(\log G\ll_\eta \log(2r(2+|t|))\)。在半径 \(1/2\) 上用绝对收敛，再对 \(\log G\) 用三圆定理，半径 \(3/2-\eta\) 上得到对数的严格小于 1 的幂次界。取指数即得所需结果，\(1/L\) 在主特征的极点处为零。对 \(1/L(s-it,\chi)\) 使用截断 Perron，将半整数端点的积分从 \(1+1/\log(2Y+2)\) 移至 \(1/2+\eta\)，取高 \((2rk(Y+2)(2+|t|))^4\)。截断误差 \(\ll (Y+1)^2\log(2Y+2)/\text{高度}\)，水平边由上界直接控制，竖直边只另损一个对数。先取足够小的 \(\eta\) 和上界中的幂次，即得 (6)。

### 2.2　一个局部算子界

固定 \(b\sim B\) 表示 \(B\le b<2B\)，\(d\) 取实子区间 \(I\subset[Y,2Y)\) 内的整数，\(BY\le 2X\)。系数 \(v_b\) 任意。设
\[
 Z(\alpha)=\sum_{b\sim B}v_b \sum_{d\in I}\mu(d)d^{it}e(\alpha bd),
 \qquad |t|\le X^5.
\]
这里先对矩形求和，不加 \(bd\le X\) 条件，后者在卷积中由 \(F\) 的支撑自动给出。令 \(J\) 为模 1 圆周上任意长 \(1/(aH)\) 的弧。要证
\[
 \sum_{h=0}^{a-1}\int_{J+h/a}|Z(\alpha)|^2\,d\alpha
 \ll_\epsilon X^\epsilon\left(1+\frac{X}{B\sqrt H}\right)\sum_b|v_b|^2 .
 \tag{7}
\]

对 \(a\) 倍弧中心作 Dirichlet 近似，写成 \(c/q+\beta\)，\(q\ll\sqrt H,\ |\beta|\ll 1/(q\sqrt H)\)，置 \(Q=aq\)。上述弧分别包含于某个 \(j/Q\) 周围 \(|\xi|\le W=C/(Q\sqrt H)\) 的弧，各对应分子模 \(Q\) 不同。被积量非负，故可扩大到全部 \(j\bmod Q\) 的和。若 \(H=1\) 取常数 \(C\) 足够大亦可。

对 \(g=(bd,Q)\) 分组，再令 \(j_0=(b,g),\, k=g/j_0,\, r=Q/g\)。写 \(b=j_0 b',\ d=kd'\)。此时
\[
 (b',k)=1,\quad (b'd',r)=1,\quad
 \mu(d)=\mu(k)\mu(d')1_{(d',k)=1}.
\]
各组数为 \(X^{o(1)}\)，可在平方前用 Cauchy。对固定组，将 \(e(j b'd'/r)\) 展开为模 \(r\) 单位群的乘法特征。对全部分子 \(j\bmod Q\) 求和时，特征系数的 Gram 矩阵精确为 \((Q/\phi(r))I\)，由加性和乘性正交相继得到。因此代价至多 \(gX^\epsilon\) 乘各特征下的平方和。模 1 情形取平凡特征即可。

为分离 \(e(\xi bd)\)，写 \(u=BY\xi\)，\(U_0=1+BYW\)。取光滑函数 \(\psi\) 支撑在 \([1/2,5]\)，在 \([1,4]\) 等于 1。用 Mellin 反演展开 \(\psi(x)e(ux)\)，其中 \(x=bd/(BY)\)。于是单特征的和除去绝对值不超过 1 的因子后为
\[
 \frac1{2\pi}\int K(u,v)A_\chi(v)M_\chi(v)\,dv,\qquad
 K(u,v)=\int_0^\infty\psi(x)e(ux)x^{iv}\frac{dx}{x},
\]
\[
 A_\chi(v)=\sum_{\substack{b\sim B\\(b,g)=j_0}}
 v_b\chi(b')(b/B)^{-iv},\quad
 M_\chi(v)=\sum_{\substack{kd'\in I\\(d',k)=1}}
 \mu(d')\chi(d')(kd')^{it}(kd'/Y)^{-iv}.
\]
模 \(r\) 不可逆的自变量由特征取零。若限 \(d\) 为奇，则 \(k\) 偶时舍弃，\(k\) 奇时把 2 并入互素条件。

用到两条估计。第一条由 (6) 得到
\[
 |M_\chi(v)|^2\ll_\epsilon (Y/k) X^\epsilon (2+|v|)^\epsilon.
\]
第二条对 \(V\ge1\) 成立
\[
 \sum_{\chi\bmod r}\int_{-V}^V|A_\chi(v)|^2dv
 \ll (rV+(B/j_0)\log(2X))\sum_b|v_b|^2.
\]
后者把平方展开，特征正交要求 \(b'_1\equiv b'_2\bmod r\)。对角代价 \(O(rV)\)，非对角核不超过 \(CB/|b_1-b_2|\)，而 \(j_0r\mid b_1-b_2\)，逐行求和并用 \(2|xy|\le |x|^2+|y|^2\) 即可。

在 \(|v|\le100 U_0\) 内，先对 \(u\) 扩展至全实线用 Fourier Plancherel，再对 \(\log x\) 用 Plancherel，算子 \(K\) 的平方积分代价为常数倍的 \(\int |A_\chi M_\chi|^2dv\)。对外部 \(|v|>100U_0,\ |u|\le U_0\)，相位无驻点，任意固定 \(A\) 次分部得 \(|K(u,v)|\ll_A |v|^{-A}\)。按 \(|v|\) 分倍长区间用相同均方估计，尾部可吸收。乘回 \(d\xi=du/(BY)\) 及分子的系数，单组总贡献不超过
\[
 X^\epsilon\frac{g}{BY}\frac{Y}{k}
       (rU_0+B/j_0)\sum_b|v_b|^2
 \ll X^\epsilon(1+QU_0/B)\sum_b|v_b|^2.
\]
最后 \(Q\ll a\sqrt H\le X/\sqrt H\)，\(QW\ll1/\sqrt H\)，且 \(Y\le2X/B\)，即得 (7)。

### 2.3　对偶、最大截断和绝对值

对同一 \(b,d\) 矩形，先固定 \(t\)，取任意系数 \(c_{bj}\) 满足 \(\sum_{b,j}|c_{bj}|^2=1\)。令 \(E_b(\alpha)=\sum_{j<H}c_{bj}e(-aj\alpha)\)。卷积的对偶型用 Parseval 和 Cauchy 控制，其平方至多
\[
 \|F\|_2^2\int_0^1\left|\sum_b E_b(\alpha)
          \sum_{d\in I}\mu(d)d^{it}e(bd\alpha)\right|^2d\alpha.
\]
把圆周分成 \(H\) 个弧族，族号 \(l=0,\dots,H-1\)。在族内
\(\alpha=(l+u)/(aH)+h/a,\ |u|\le1/2\)。
将 \(E_b\) 展开为
\[
 \sum_{\nu\ge0}\frac{(-2\pi i u)^\nu}{\nu!}\,v_{b,l,\nu},
 \qquad v_{b,l,\nu}=\sum_{j<H}c_{bj}(j/H)^\nu e(-jl/H)
\]
且 \(0^0=1\)。离散正交给 \(\sum_{b,l}|v_{b,l,\nu}|^2\le H\)。每一阶用 (7)，再以 Minkowski 求和，常数至多损 \(e^\pi\)。得到
\[
 \sum_{n\in\mathcal N}\sum_{b\sim B}
 \left|\sum_{d\in I}\mu(d)d^{it} F(n-bd)\right|^2
 \ll_\epsilon X^\epsilon\|F\|_2^2(H+X\sqrt H/B).
 \tag{8}
\]
所有端点最大值可以同时保留。只需 \(1\le y\le X\)，更小的端点为空，更大的端点可截至 \(X\)。对 \(1_{d\le y}\) 以 \(\lfloor y\rfloor+1/2\) 为端点用截断 Perron，实部 \(1/\log(2X)\)，高度 \(X^4\)。每项误差 \(O(X^{-3})\)，全行的绝对误差至多 \(O(X^{-2}\|F\|_2)\)。积分取绝对值后端点幂一致有界，权总质量 \(O(\log X)\)。额外 \(d^{-1/\log(2X)}\) 在 (6) 用分部求和吸收。对积分应用 Minkowski，再按 \(d\) 倍长段相加，得 (8) 的行内最大值版。最后在各 \(b\) 倍长段内用 Cauchy，合并 \(O(L)\) 段即得 (5)。整个证明保留了每条乘法直线与 \(F\) 的加法交叉项。


## 3　从乘法卷积到真实素数分布

**普通主项。** 对偶数 \(N\)，令
\[
 F_N(s)=\sum_{(d,N)=1}\frac{\mu(d)}{\phi(d)d^s}
       =\frac{G_N(s)}{\zeta(1+s)},\qquad
 G_N(s)=\prod_{p\mid N}\frac1{1-p^{-1-s}}
         \prod_{p\nmid N}\frac{1-p^{-s}/(p-1)}{1-p^{-1-s}} .
\]
在 \(\Re s\ge-1/4\)，第二个乘积的非恒定系数绝对质量由 \(\sum_p O(p^{-7/4})\) 控制。第一个乘积的绝对质量 \(\ll_\varepsilon N^\varepsilon\)，由逐素数比较 \((1-p^{-3/4})^{-1}\le p^\varepsilon\)（去掉有限个小素数）即可。利用 (6) 和分部求和，\(1/\zeta(1+s)\) 的系数在 \(s=0\) 的截断尾为 \(O_\varepsilon(D^{-1/2+\varepsilon})\)，加一个对数亦然。相同的系数绝对质量估计可做到 \(\Re s=-1/3\)，足以在 \(-1/4\) 吸收一个对数因子。与 \(G_N\) 卷积后，两条尾界均为 \(O_\varepsilon(X^\varepsilon D^{-1/4})\)。用 \(F_N(0)=0\) 和 \(F_N'(0)=G_N(0)=\mathfrak S(N)\)，对 \(1\le m\le X,\ 1\le D\le X\) 得
\[
 \sum_{\substack{d\le D\\(d,N)=1}}\frac{\mu(d)}{\phi(d)}
       \log(m/d)
 =\mathfrak S(N)+O_\varepsilon(X^\varepsilon D^{-1/4}).
 \tag{9}
\]
右侧不含待证的素数配对。欧拉乘积在 \(p=2\) 的因子为 2，已体现在奇偶局部常数里。

**用到的素数估计。** GRH 下，对非主特征 \(\chi\bmod r\) 和 \(r\le X^C,\ |t|\le X^C,\ y\le X\)，有
\(\sum_{p\le y}\chi(p)p^{it}\ll_{\varepsilon,C}\sqrt y X^\varepsilon\)。
可在 (6) 同样的移线中改用 \(-L'/L\)，在 \(1/2+\eta\) 右边由对解析对数作 Cauchy 导数估计得对数损失。剔掉真幂后分部求和即得。普通算术级数计数也可直接用标准 GRH 推论
\(\pi(y;d,a)=\operatorname{Li}(y)/\phi(d)+O(\sqrt y\log^2(2dy))\)，\((a,d)=1\)。当只需要固定幂次节省时，用前面的 \(X^\varepsilon\) 损失也足够。

## 4　输入 A 的部分定理

对第 1 节任一组的指标 \(F=1_{\mathcal C_{ki}}\)，也可以取整个 \(1_{\mathcal C_k}\)。对非主特征模 \(r\le X\)，有
\[
 \sup_{y\le X}\left|\sum_{m\le y} F(m)\chi(m)\right|
   \ll_\varepsilon X^{1/2+\varepsilon}.
 \tag{10}
\]
证明时，把最小素因子落入一段写成两个下限条件之差。对任一下限 \(u\ge z\)，设
\(P_u(s,\chi)=\sum_{u\le p\le X}\chi(p)p^{-s}\)。
对应恰 \(k\) 个素因子、允许重复的 Dirichlet 多项式由
\[
 [v^k]\exp\left(\sum_{j=1}^k\frac{v^j}{j}P_u(js,\chi^j)\right)
\]
给出。在 \(\Re s\ge1/2+\eta,\ |\Im s|\le X^5\)，\(j=1\) 项由第 3 节的扭转素数估计分部求和得 \(O_\varepsilon(X^\varepsilon)\)；\(j\ge2\) 各项直接绝对收敛有界。这个有限多项式支撑至 \(X^k\)，系数模至多 1。以 \(1+1/L\) 为起线，半整数端点至多 \(X+1/2\)，截断 Perron 用高 \(X^4\)，误差 \(O(X^2 L/X^4)\)，移线至 \(1/2+\eta\)，即可得 (10)。这里没有把非主特征的高次幂误当成非主特征。

**定理二。** 对任意固定 \(A,\varepsilon>0\)，任意 \(\mathcal N\) 如定理一，
\[
 \#\{N\in\mathcal N:\ 2\mid N,\ \mathcal D_{23}(N)>X/L^A\}
   \ll_{A,\varepsilon}X^\varepsilon\sqrt H.
 \tag{11}
\]
同样结论可同时覆盖 \(k=4,5\) 的分组。这给出独立分布假设的部分情形，不把任何已知“几乎所有偶数可配对”结果当作输入。

**证明。** 对 \(\sum_{m<N} F(m)\vartheta(N-m)\)，先把 \(\vartheta\) 换成 \(\Lambda\)，误差 \(O(\sqrt X L^2)\)。展开
\(\Lambda(n)=\sum_{bd=n}\mu(d)\log b\)，在 \(D=X^{1/2-\eta}\) 处按 \(d\) 切开，其中 \(0<\eta<\min(0.001,\varepsilon/10)\)。

小 \(d\) 部分中，若 \((d,N)>1\)，则 \(m\) 与 \(N\) 共享一个大于等于 \(z\) 的素因子。此类 \(m\) 总数 \(O(X/z)\)，乘 \(\tau(N-m)L\) 仍为 \(O_\epsilon(X^{1+\epsilon}/z)\)。对互素 \(d\)，以 (10) 和分部求和处理条件 \(m\equiv N\bmod d\)。主特征给出的 \((m,d)=1\) 限制可去掉，总损失不超过
\[
 XL\sum_{d\le D}\frac1{\phi(d)}
       \sum_{\substack{p\mid d\\p\ge z}}\frac1p
 \ll X L^{O(1)}/z.
\]
在分部求和中令 \(m\) 止于 \(N-1\)，故 \(\log((N-m)/d)\) 的大小和总变差均为 \(O(L)\)。非主项总误差 \(O_\epsilon(D X^{1/2+\epsilon})\)。对主项在每个 \(m\) 上用 (9)，得
\[
 \mathfrak S(N)\sum_{m<N}F(m)+O_\eta(X^{1-c_\eta})
\]
其中 \(c_\eta>0\)。这是对每个中心的估计。

大 \(d\) 部分必有 \(b\le X/D\)。由 (5) 的差分截断版，乘 \(\log b\) 和合并全部 \(O(L)\) 个组只损对数。由于 \(\|F\|_2^2\le X\)，大 \(d\) 误差按中心求平方和至多
\[
 \ll_\epsilon X^{2+\epsilon}\big(\sqrt H+H X^{-1/2+\eta}\big).
\]
取足够小的辅助 \(\epsilon,\eta\)，用 Chebyshev 即得 (11)。在任何项数 \(H\ge X^\kappa\)、\(\kappa>0\) 固定的等差数列上，例外比例都趋零。长度再短时仍有 (11)，但右端可能超过项数，尤其没有处理单点。

**推论。** 若中心集包含于一个秩为 \(r\) 的正则广义等差数列
\(\{a+\sum_{i=1}^r q_i n_i:0\le n_i<L_i\}\) 且各项表示唯一，记 \(V=\prod L_i\)。沿最长维切片，再与二进段相交，有至多
\(O_\varepsilon(X^\varepsilon V^{1-1/(2r)})\) 个例外。这里直接使用切片，不需要额外的逆定理。

## 5　另一条分布输入与绝对值证书

对奇 \(b\ge3\)，定义
\[
 C_b(N)=\sum_{\substack{d\ge3,\ d\ {\rm odd}\\
                        N-bd\ {\rm odd\ prime}}}\mu(d),\qquad
 \mathcal E_U(N)=\sum_{\substack{3\le b\le U\\2\nmid b}}(\log b)\,|C_b(N)|.
 \tag{12}
\]
真素数是 \(N-bd\)，补数 \(bd\) 永远合成。\(C_b\) 等于两个可分开计数的真素数集合的差，按 \(d\) 平方自由且 \(\Omega(d)\) 为偶或奇划分。既不指定某个候选，又逐 \(b\) 取绝对值，排除了只求一个总带符号和的情形。这里和下文均省略 \(p=2\)，对 \(N>4\) 无实际配对损失。

**输入 B**　取 \(U=X^{13/25}\)，要求
\[
 \mathcal E_U(N)\le0.90\,\mathfrak S(N)N/\log N .
 \tag{13}
\]
此处用 \(\log N\) 以便逐点计算，因 \(L/\log N=1+O(1/L)\)，这不影响渐近常数。在第 6 节还将严格缩短待估的模数范围，并保留足够的主项。

**逐点下界。** 设 \(U\ge\sqrt X L^5\)，\(U\le X^{0.6}\)。第 3 节的方法给出
\[
 \boxed{\qquad R(N)\ge
 (1-o(1))M_N-\mathcal E_U(N)/L.\qquad}
 \tag{14}
\]
特别是 \(X^{13/25}\) 对充分大的 \(X\) 落在此范围。证明对
\(\sum_{3\le p<N,\ p\ {\rm prime}}\Lambda(N-p)\)
展开 \(\mu*\log\)，现在按 \(b\) 分割。\(b\le U\) 中 \(d=1\) 非负，可保留或丢弃；\(b=1\) 的权为零。其余的损失至多 (12)。对 \(b>U\) 只有 \(d\le X/U\)，非互素的 \(d\) 只可能来自 \(p\mid N\)，总损失 \(X^{o(1)}\)。用 GRH 的算术级数素数定理和分部求和替换 \(p\) 的测度，误差
\(\ll (X/U)\sqrt X L^3\ll X/L^2\)。
总主项为
\[
 \int_2^N\left[\sum_{\substack{d<(N-t)/U\\(d,N)=1}}
 \frac{\mu(d)}{\phi(d)}\log((N-t)/d)\right]\frac{dt}{\log t}.
\]
当 \(N-t\ge X^{.9}\)，应用 (9) 的实参数版本，方括号为 \(\mathfrak S(N)+O(X^{-c})\)。其余部分用 \(O(L^2)\) 控制。这里及下文用 \(\sum_{d\le x}1/\phi(d)\ll\log(2x)\)，由 \(d/\phi(d)=\sum_{h|d}\mu^2(h)/\phi(h)\) 得到。最后减去真素数幂贡献 \(O(\sqrt X L^2)\)，每个素数配对的对数权至多 \(L\)，得 (14)。

**独立的部分定理。** 对所有 \(U\le X\)，定理一取 \(F\) 为奇素数指标，得
\[
 \sum_{N\in\mathcal N,\ 2\mid N} \mathcal E_U(N)^2
 \ll_\epsilon X^{2+\epsilon}(\sqrt H+HU/X).
 \tag{15}
\]
因而对任何固定 \(A>0\)，超过 \(X/L^A\) 的中心至多
\(O_{A,\varepsilon}(X^\varepsilon(\sqrt H+HU/X))\) 个。若 \(U=X^{1/2+o(1)}\)，就是 \(O_{A,\varepsilon}(X^\varepsilon\sqrt H)\)。式 (12) 也可将每个内和换成任意子区间上的最大绝对值而不改变这一结论。

**不依赖 GRH 的部分情形。** 对 \(U\le X^{0.6}\)，在全二进段上可把例外数无条件控制为 \(O_A(X/L^A)\)，阈值也可取任意给定的 \(X/L^{A'}\)。用 [Green–Tao 正文公式 (1.1) 所述的 Davenport 指数和估计](https://arxiv.org/pdf/0807.1736#page=2)，任意 \(J\) 有
\[
 \sup_\alpha\left|\sum_{d\le X/b,\ d\ {\rm odd}}\mu(d)e(\alpha d)\right|
 \ll_J (X/b)L^{-J}
\]
（奇数限制用两个加性相位）。卷积 Parseval 后固定 \(b\) 的均方根至多 \(O_J(\sqrt X(X/b)L^{-J})\)。用 Minkowski 加总 \(\log b\) 权，只损两个对数幂，再取足够大的 \(J\)。这里只证明分布输入的平均情形，未对单个例外中心使用任何推断。

**与文献关系。** [Huang–Li 的文章第 1 节](https://arxiv.org/pdf/2005.03811#page=4) 已讨论普通及 Möbius 扭曲的 Elliott–Halberstam 条件。本文 (12) 使用的是除去 \(b\) 之后的 \(\mu(d)\)，只要求 \(N-bd\) 这条仿射线上的平均，且 \(b,d>1\)。本文没有调用该文的猜想，也不对这些推导声称文献首创。


## 6　完整真素数表上逐中心去掉小乘法因子

本节的结果将剩余的相关估计限制到第一因子含有大素因子、第二因子可设大小下界的真分解。令
\[
 \gamma=\frac1{50}\ell^{-1/4},\quad
 w=X^{1/\ell^2},\quad K=X^{\gamma/3},\quad U=X^{1/2+\gamma},
 \qquad
 \mathcal E_*(N)=\sum_{\substack{3\le a\le U\\2\nmid a\\P^+(a)>w}}
                  (\log a)|C_a(N)|.
\]
也可以固定 \(\gamma=1/50\)。对充分大的 \(X\)，两种情形都满足 \(\gamma\le1/50\)。

**定理三。** 逐个偶数一致有
\[
 R(N)\ge (1-O(\ell^{-3/4}))M_N-\mathcal E_*(N)/L .
 \tag{16}
\]
因此 (13) 的左端可替换为 \(\mathcal E_*\)，对变动的 \(\gamma\) 又有 (15) 的平方根例外数。相关和中的 \(a\) 至少含一个大于 \(w\) 的素因子。若再要求内和满足 \(ad>X^{.9}\)，舍弃部分的总损失 \(O(X^{.9}L^2)\) 可吸收，故此时还可要求 \(d>X^{.38}\)。这些真分解与素补数互斥。

### 6.1　一个只用素数上界筛的估计

固定 \(0<\delta\le .01\)，令
\(G_t(m)=\prod_{q\mid m,\ q\ {\rm prime}}\min(2,|t|\log q/L)\)。
对奇素数 \(p<N\)，\(m=N-p\)，有
\[
 \sum_{p}1_{\{P^-(m)\le X^\delta\}}G_t(m)
 \ll \delta(1+|t|)^3\,\mathfrak S(N)X/L^2+X^{.1}.
 \tag{17}
\]
这是绝对值上界。先固定 \(\beta=.01/(1+|t|)\)，\(z_0=X^\beta\)，\(R_0=X^{.01}\)。可删 \(p\mid N\) 或 \(p\le R_0\)，因 \(G_t(m)\le\tau(m)\) 付出 \(O(X^{.1})\)。若 \(z_0<2\)，则 \(|t|\gg L\)。当 \(X^\delta<2\) 左边为空，否则 \(\delta\gg 1/L\)，此时可用
\(\sum_p\tau(N-p)\ll\mathfrak S(N)X\)。
后式由除数配对、对 \(d\le\sqrt X\) 筛 \(N-dk\) 的单维上界及 \(\sum 1/\phi(d)\ll L\) 立即得到。下述筛法去掉第二种禁类就是所需的单维上界。

现设 \(z_0\ge2\)。先算不要求小素因子的总量。在 \(q\le z_0\) 处留权 \(\alpha_q=|t|\log q/L\le.01\)。大素因子的贡献至多为 \(m\) 的 \(z_0\)-粗部分的约数个数，故可用两倍的粗除数 \(d\le\sqrt X\) 个数控制。若 \(\delta\le\beta\)，则为了计算 (17)，另标记一个 \(r\le X^\delta\) 的素因子，取出权 \(\alpha_r\)，并将其从后面小素数的乘积中删去。无标记时取 \(r=1\)，外部权为 1。

写 \(m=rdk\)。有 \((rd,N)=1,\ P^-(d)>z_0,\ k\le T=X/(rd)\)，\(T\ge X^{.49}\)。对每个素数 \(q\le R_0\) 禁止 \(N-rdk\equiv0\bmod q\)。另对 \(q\le z_0,\ q\ne r\)，独立地以概率 \(1-\alpha_q\) 禁止 \(k\equiv0\bmod q\)。随机化只作用在筛的禁类选择上。取期望恰好恢复乘积权。

说明所用上界。对固定选择，令 \(\nu(q)\) 为禁类数，\(g(q)=\nu(q)/q\)，\(h(q)=g(q)/(1-g(q))\)，忽略零禁类。所有筛权和的指标包括下面的 \(r'\) 均限制为筛素数支撑、至多 \(D_0\) 的平方自由整数。若禁满所有剩余类，计数直接为零。其余情形以平方自由数乘性延拓，令 \(D_0=X^{.1}\) 和 \(G=\sum_{d\le D_0}h(d)\)，各和只含筛素数支撑。取
\[
 \lambda_d=\frac{\mu(d)}G\prod_{q\mid d}(1-g(q))^{-1}
            \sum_{\substack{e\le D_0/d\\(e,d)=1}}h(e).
\]
将 \(e\) 乘 \(d\) 的各个约数可见 \(|\lambda_d|\le1\)。展开平方并利用
\(\sum_{d:r'\mid d}\lambda_d g(d)=\mu(r')h(r')/G\)，得到
\[
 \sum_{d,e}\lambda_d\lambda_e g([d,e])
 =\sum_{r'}h(r')^{-1}\Big(\sum_{r'|d}\lambda_dg(d)\Big)^2=1/G .
\]
上式内和恒等式也可由 \(\lambda_d g(d)=G^{-1}\mu(d)\sum_{d\mid e,e\le D_0} h(e)\) 直接验证。故筛余不超过 \(T/G+O(D_0^2 L^2)\)。全欧拉积归一化相当于独立选 \(q\) 的概率为 \(g(q)\)，选中乘积的对数均值至多 \(2\log R_0+O(1)\)，Markov 给
\(G\ge\frac12\prod(1-g(q))^{-1}\)。

取期望时各 \(q\) 独立，通常两禁类的局部密度为 \(1-(2-\alpha_q)/q\)，超过 \(z_0\) 则为 \(1-1/q\)。用 Mertens 公式、\(\sum_{q\le z_0}\alpha_q/q\ll1\)，以及对 \(q\mid Nrd\) 的局部修正，所得上界为
\[
 \ll \frac{\mathfrak S(N)\,T}{\log R_0\log z_0}
            \frac{rd}{\phi(rd)} .
\]
其中 \(q=2\) 只产生绝对常数。若有标记，\(q=r\) 处同时省去两种禁类，修正至多 \(r/(r-2)\le3\)，只出现一次。其余 \(q>2\) 的修正至多 \((q-1)/(q-2)\)，这与 \(q/(q-1)\) 只差可乘的 \(1+O(q^{-2})\)。取整误差因 \(T\ge X^{.49}\) 可吸收。

对 \(d\) 求和用
\(\sum_{d\le\sqrt X,P^-(d)>z_0}1/\phi(d)\ll1/\beta\)，由逐素数欧拉积可见。若有标记，再乘 \(\sum_{r\le X^\delta}\alpha_r/\phi(r)\ll |t|\delta\)。无标记的总上界为 \(O(\mathfrak S X/(\beta^2 L^2))\)，当 \(\delta>\beta\) 已足够；有标记则直接给出 (17)。

### 6.2　主项的平滑切分

选固定光滑过渡函数，令 \(0\le\chi\le1\)，在 \(v\le1/2+\gamma/3\) 为 1，在 \(v\ge1/2+2\gamma/3\) 为 0，导数第 \(j\) 阶 \(O_j(\gamma^{-j})\)。令 \(f(v)=v\chi(v)\) 在 \(v\ge0\) 成立，负半轴上光滑延拓并在 \(-1\) 之前截断。设
\[
 W(m)=\sum_{bd=m}\mu(d)\,L f(\log b/L).
\]
与第 5 节相同，对 \(\Lambda(m)-W(m)\) 只有 \(d\le X^{1/2-\gamma/3}\)，权 \(\log b(1-\chi(\log b/L))\) 总变差 \(O(L)\)。GRH 逐模数误差累加至多 \(O(X^{1-\gamma/3}L^3)\)。对连续积分内的 \(m=N-t\ge X^{.9}\)，在 \(d\le X^{.3}\) 已有 \(1-\chi=1\)。其余 \(d\) 的影响按 (9) 的尾和及分部求和是一致的负幂次误差。和第 5 节一样处理较小的 \(m\)，得到
\[
 \sum_{p<N,\ p\ {\rm odd\ prime}}(\Lambda-W)(N-p)
 =\mathfrak S(N)\operatorname{Li}(N)+O(X/L^2).
\]

用 Fourier 反演 \(f(v)=(2\pi)^{-1}\int\widehat f(t)e^{itv}dt\)，有
\[
 W(m)=\frac{L}{2\pi}\int\widehat f(t)m^{it/L}
                     \prod_{q|m}(1-q^{-it/L})dt.
\]
对五阶导数分部积分，
\(\int|\widehat f(t)|(1+|t|)^3dt\ll\gamma^{-5}\)。
式 (17) 以 \(\delta=\ell^{-2}\) 给出
\[
 \sum_{\substack{p<N\\P^-(N-p)\le w}} |W(N-p)|
 \ll \ell^{-2}\gamma^{-5}\mathfrak S(N)X/L+X^{.2}
 \ll \ell^{-3/4}\mathfrak S(N)X/L.
 \tag{18}
\]
这是对每个中心成立的估计，所有小素因子已经由实际整数的未加权分解处理。

### 6.3　从粗数恢复普通 Möbius 相关

在剩余项中 \(b,d\) 均为 \(w\)-粗数，\(b>1\) 的每个素因子都大于 \(w\)，而 \(b=1\) 权为零。使用精确恒等式
\[
 \mu(d)1_{P^-(d)>w}=\sum_{\substack{k|d\\P^+(k)\le w}}\mu(d/k),
\]
这是逐素数幂即可验证的卷积。取 \(d=ke\)，\(k>K\) 的绝对损失至多
\[
 \ll X L^2\sum_{k>K,\ P^+(k)\le w}\frac1k
 \ll X L^2(\log w)\exp[-\log K/\log w].
\]
后一界是 Rankin 取 \(1/\log w\) 的欧拉积上界，因
\(\sum_{q\le w}(q^{1/\log w}-1)/q\ll1\)。\(\log K/\log w=\gamma\ell^2/3\) 快于 \(\ell\)，故比任意给定的 \(X/L^A\) 都小。对 \(k\le K\)，令 \(a=bk\)。\(b\) 粗而 \(k\) 光滑，拆法唯一，且 \(a\le U,\ P^+(a)>w\)。原权 \(L f(\log b/L)\) 在 0 与 \(\log a\) 之间。项 \(e=1\) 非负，可丢掉，其余合计下界 \(-\mathcal E_*(N)\)。去真幂再除以 \(L\)，得到 (16)。

本节也给出另一种可检验的更窄形式。可以直接以 \(w\)-粗的 \(b,d>1\)，\(b\le X^{1/2+2\gamma/3}\)，在每个 \(b\) 上对粗 \(d\) 的 \(\mu(d)\) 和取绝对值。上面的唯一分解及尾估计对逐 \(b\) 的绝对值仍成立，另加 \(O(U L)\) 处理 \(e=1\) 即可，所以 (15) 的例外结论继续适用。


## 7　逐中心消去一整段模数

本节的估计不使用 (1)、(13) 或配对存在性。其优点是每个中心都适用，代价是先合并一段乘法分解再取绝对值。这个次序不能倒置。

**定理四。** 固定 \(0<\eta<1/2\)，任意区间 \(I\subset[X^\eta,X^{1-\eta}]\)，对任意
\(0<c<3/2-\sqrt2=0.085786\ldots\) 一致有
\[
 \boxed{\quad
 \sum_{p<N,\ p\ {\rm odd\ prime}}
   \left|\sum_{\substack{bd=N-p\\ b\in I}}\mu(d)\right|
 \ll_{\eta,c} X/L^{1+c}.\quad}
 \tag{19}
\]
把 \(b\in I\) 换成 \(d\in I\) 仍成立。外层若乘 \(\log p\)，右端改为 \(X/L^c\)。特别地，\(b\) 端可以涵盖平方根两侧的同一个长区间。这里给出证明的所有损失，便于检查中间的对数余量。

### 7.1　光滑部分与双重筛选

取 \(z_1=X^{\eta/(10^4\ell)}\)，\(u=\log z_1\)。将 \(m=N-p=s v\)，其中 \(s\) 收集 \(m\) 中所有不大于 \(z_1\) 的素数幂，\(P^-(v)>z_1\)。可去掉 \(p\mid N\) 或 \(p\le z_1\)，损失 \(X^{o(1)}\)。又可去掉 \(s>X^{\eta/4}\)，损失至多
\[
 \ll XL\sum_{\substack{P^+(s)\le z_1\\s>X^{\eta/4}}}\frac{\tau(s)}s
 \ll XL u^2\,e^{-2500\ell}.
\]
这里用 \(\tau(sv)\le\tau(s)\tau(v)\)、\(\sum_{v\le y}\tau(v)\ll y\log(2y)\)，以及第 6 节同型的 Rankin 估计。

设 \(I=(A,B]\)，写 \(d=he,\ b=(s/h)k\)，其中 \(h\mid s,\ ek=v\)。内和成为
\[
 \sum_{ek=v}\mu(e)
    \sum_{\substack{h|s\\ sk/B\le h<sk/A}}\mu(h).
\]
记 \(W=\log(B/A)\)，\(w_s(y)=\sum_{h|s}\mu(h)1_{y\le\log h<y+W}\)。故先对 \(e,k\) 三角不等式后保留的权是 \(|w_s(\log(sk/B))|\)。有贡献必满足
\(k\ge X^{3\eta/4}\)，\(K_1=X/(sk)\ge X^{3\eta/4}\)。
固定 \(s,k\)，计数 \(e\le K_1\) 要求 \(e\) 粗且 \(N-ske\) 为素数。对 \(q\le z_1\) 禁止 \(e\equiv0\) 和 \(ske\equiv N\bmod q\)。因 \((sk,N)=1\)，除 \(q|Nsk\) 外禁两个类。上界为
\[
 \ll K_1\ell/u^2 .
\]
其筛积由 Mertens 及 \(Nsk/\phi(Nsk)\ll\ell\) 得出。为明确取整误差，可只用截在 \(J=2\lceil50\ell\rceil\) 的偶阶 Bonferroni。遗漏的主项不超过
\((2\ell+O(1))^{J+1}/(J+1)!\ll L^{-50}\)，取整误差
\(\ll\sum_{d\le z_1^J}2^{\omega(d)}\ll X^{\eta/8}\)，可吸收。相同办法只禁零类并分部求和，任意 \(a\le b\) 中粗 \(k\) 的倒数和不超过
\(O(\log(b/a)/u+X^{\eta/8}/a)\)。

按 \(h|s\) 的窗口端点将 \(k\) 分成 \(O(\tau(s))\) 个区间，端点可另算。每段权至多 \(\tau(s)\)，取整误差乘调和权后总共 \(O(X^{1-\eta/2})\)。于是 (19) 的左端至多
\[
 \ll XL^{-10}+
  \frac{X\ell}{u^3}
    \sum_{\substack{s\le X^{\eta/4}\\P^+(s)\le z_1}}
       \frac1s\int_\mathbb R |w_s(y)|\,dy.
 \tag{20}
\]
若条件改为 \(d\in I\)，则固定粗 \(e\)，筛粗 \(k\)，取窗口
\(\log h\in(\log(A/e),\log(B/e)]\)，其余相同。窗口端点并不影响连续积分，离散端点已计入取整误差。

### 7.2　倾斜权和 Plancherel

令 \(r=1/\sqrt2\)。对 (20) 的调和积分用 Cauchy，第一因子平方用权 \(r^{-\omega(s)}\) 乘支集长度，第二因子平方用权 \(r^{\omega(s)}|w_s|^2\)。第一项至多
\[
 O(L)\prod_{q\le z_1}\left(1+\frac{1/r}{q-1}\right)\ll L u^{1/r},
\]
因为支集长度至多 \(W+\log s\ll L\)。第二项可把 \(s\) 扩到全部 \(z_1\)-光滑数。由 Plancherel 至多为常数倍的
\[
 \int_\mathbb R\min(W^2,t^{-2})
       \prod_{q\le z_1}\left(1+\frac{r|1-q^{it}|^2}{q-1}\right)\,dt
 \ll u^{2r}\int_\mathbb R
      \frac{\min(W^2,t^{-2})}{|\zeta(1+1/u+it)|^{2r}}\,dt.
\]
乘积比较只需展开对数，使用
\(\sum_{q\le z_1}(1-q^{-1/u})/q+\sum_{q>z_1}q^{-1-1/u}\ll1\)，素数和可由 Chebyshev 上界分部求和。

最后积分在 \(|t|\le1\) 的部分利用 \(\zeta\) 的极点，倒数至多 \(C(|t|+1/u)\)。由于 \(2r>1\) 且 \(W\le L\)，这一部分为 \(O(1+W/u^{2r})=O_\eta(1)\)。对 \(|t|>1\)，先用 \(x^{2r}\le1+x^2\)，再用
\[
 \int_\mathbb R\frac{|1/\zeta(\sigma+it)|^2}{\sigma^2+t^2}\,dt
   =2\pi\int_1^\infty
       \left|\sum_{n\le y}\mu(n)\right|^2y^{-2\sigma-1}\,dy\ll1,
 \qquad \sigma=1+1/u.
\]
这是 Mellin Plancherel，(6) 给出的 \(O(y^{3/4})\) 已足够。将两因子开方，调和积分至多 \(O_\eta(L^{1/2}u^{\sqrt2})\)。代入 (20) 得
\[
 \ll_\eta X L^{-5/2+\sqrt2}\ell^{4-\sqrt2},
\]
从而得到 (19)。

### 7.3　应用到折半的对数窄带

取 \(Y=\sqrt X L^5,\ V=\sqrt X\exp(-L^{.07})\)。现在允许 \(b=1\)，定义
\[
 C_b^\circ(N)=\sum_{\substack{d\ge1\\N-bd\ {\rm odd\ prime}}}\mu(d),
 \qquad
 \mathcal E_{\rm short}(N)=
   \sum_{\substack{1\le b\le V\\ b\ {\rm odd}}}
                    \log(Y/b)\,|C_b^\circ(N)|.
\]
用恒等式
\(\sum_{bd=m}\mu(d)\log(b/Y)=\Lambda(m)-(\log Y)1_{m=1}\)。
\(b>Y\) 的主项仍是 \(\mathfrak S(N)\operatorname{Li}(N)+O(X/L^2)\)，第 5 节证明中将 (9) 的 \(\log m\) 改成 \(\log(m/Y)\) 即可。对于 \(V<b\le Y\)，所有端点都在 \([X^{.4},X^{.6}]\) 内，权的变差为 \(O(L^{.07})\)。由 (19) 取 \(c=.08\)，对 \(b\) 作分部求和，得到
\[
 \sum_{p<N,\ p\ {\rm odd\ prime}}
 \left|\sum_{\substack{bd=N-p\\ V<b\le Y}}\mu(d)\log(b/Y)\right|
 \ll X/L^{1.01}.
 \tag{21}
\]
这里先对每个端点应用 (19) 再对端点积分，没有把端点最大值放进每个 \(p\) 的内和。于是
\[
 R(N)\ge (1-o(1))M_N-\mathcal E_{\rm short}(N)/L.
\]
(5) 也给这项输入的任意等差数列平均版。此式不是无素补数的 (12)。为了对数权在折半处消失，付出的独立输入是 \(b=1\) 的 \(\sum_p\mu(N-p)\)。式 (21) 证明的是真实的逐中心子区间，不能据此把未解决的整个小 \(b\) 和的绝对值都去掉。

## 8　主推版本 A′　真素数在等差数列中的粗商分布

这一节也可以独立阅读第 1 节的常数之后直接使用。它只要求一个素数模数 \(q\) 上的真实素数分布。商不需要预先指定素因子个数。它还允许把任务书中的带符号影子直接代入**同一条**充分条件。

取 \(z_*=X^{1/8},\ Q_*=X^{4/9}\)。记
\[
 J_q(N)=\sum_{\substack{r\ge q,\ P^-(r)\ge q\\qr<N}}
            \big(\vartheta(N-qr)-\mathfrak S(N)\big)
 \qquad(z_*\le q\le Q_*,\ q\ {\rm prime}).
\]
固定一个由区间组成的划分 \(\mathcal P\)，将 \([z_*,Q_*]\) 分为 \(J\) 组，可用二进段，也可让每个素数单独一组。置
\[
 \mathcal J_{\mathcal P}(N)=
  \sum_{I\in\mathcal P}\left|
     \sum_{\substack{q\in I,\ q\ {\rm prime}\\q\nmid N}}J_q(N)\right|.
 \tag{22}
\]
按单个素数时，这是 \(p\equiv N\bmod q\) 的素数分布，还要求商 \((N-p)/q\) 没有小于 \(q\) 的素因子且不为 1。权在每个真实加法相关之后取绝对值。让 \(B(N)\) 为 \(z_*\le p\le N-z_*\) 的真素数中，满足 \(N-p=q r,\ Q_*<q\le r\) 且 \(q,r\) 都为素数的项数。允许 \(r=q\)。

**输入 A′**　对所有充分大的偶数要求
\[
 \boxed{\qquad \mathcal H_{\mathcal P}(N):=
       \mathcal J_{\mathcal P}(N)/L+B(N)\ \le\ M_N .\qquad}
 \tag{23}
\]
全部统计只取合数补数。下面给出逐点的真下界和这个输入的独立部分证明。以二进分组版为首选。逐 \(q\) 版要求更强，能分别检查每一条素数等差数列。

### 8.1　逐中心的下界

把 (2) 中的 \(1/6\) 换为 \(1/u\)，记相应的所有质量之和为 \(B_0(u)\)，含 \(A_1=1\)，\(u\ge1\)。在 \(1\le u\le2\) 时 \(B_0=1\)。从最小素因子积分，按剩余乘积的总指数归一化，得
\[
 B_0(u)=1+\int_{1/u}^{1/2}\frac{B_0((1-t)/t)}{t(1-t)}\,dt
       =1+\int_1^{u-1}B_0(v)\frac{dv}{v}\quad (u\ge2).
\]
在 \([2,3]\) 上有 \(B_0(u)/u=(1+\log(u-1))/u\le.568\)。例如 \(.568u-1-\log(u-1)\) 的全局最小值为 \(.568+\log(.568)>0\)。由 \(B'_0(u)=B_0(u-1)/(u-1)\) 逐个单位区间继承这个上界。因此 \(B_0(8)-1\le3.544\)。

以 \(X^{.499}\) 为水平在 \(z_*\) 下筛，第 1 节同一公式给出
\[
 S_*\ge(c_*-o(1))M_N,\qquad c_*=(2/.499)\log(2.992)>4.39.
\]
这里 \(S_*\) 只计 \(z_*\le p\le N-z_*\) 且 \(P^-(N-p)\ge z_*\) 的行，线性筛参数 \(3.992<4\)。最小素因子超过 \(Q_*\) 的粗合数只能是平衡半素数。它们未加权的整数质量为
\[
 A_{\rm bal}=\int_{4/9}^{1/2}\frac{dt}{t(1-t)}
  =\log(5/4),\qquad .223<A_{\rm bal}<.224 .
\]
对这些半素数按 (10) 用切换上筛，筛界取 \(X^{1/6}\)，至多遗漏 \(X^{1/6}\) 个小 \(p\)。故逐点有
\[
 B(N)\le(4.009 A_{\rm bal}+o(1))M_N .
 \tag{24}
\]
其余粗合数的整数质量至多 \(3.544-A_{\rm bal}+o(1)\)。若 \(q\mid N\)，\(p=N-qr\) 素数只能是 \(q\)，这些行共 \(O(L)\) 个。其余行用 (22)，并如第 1 节处理 \(p<X/L^4\)，有
\[
 R(N)\ \ge\ (4.39-3.544+A_{\rm bal}-o(1))M_N
             -\frac{\mathcal J_{\mathcal P}(N)}{L-4\log L}-B(N).
 \tag{25}
\]
特别地，(23) 保证 \(R(N)\ge .06 M_N\)。只假设 \(\mathcal J_{\mathcal P}\le .10 M_N L\) 也足以由 (24) 推出 (23)，并可直接由 (25) 得 \(R(N)\ge.07 M_N\)，因为
\(4.39-3.544-3.009\cdot .224-.10>.071\)。

### 8.2　同一输入对影子的检验

对任意给定的实补数权 \(F(m)\) 定义
\[
 U(m)=1_{\{z_*\le N-m\le N-z_*,\ P^-(m)>Q_*\}},
 \quad B_F(N)=\sum_{p<N,\ p\ {\rm prime}}[U(N-p)-F(N-p)]_+.
 \tag{26}
\]
真实 \(F=P\) 时 \(B_P=B\) **逐行精确成立**，因为区间中所有大于 \(Q_*\) 的素补数在正部中恰好不收费，所有被收费的整数恰好为前述平衡半素数。式 (26) 提供了将同一项移植到带权表的定义。实际研究或计算 (23) 时只需列举平衡半素数，不需先知道任何素补数。

保持左端枚举为全体未加权真素数。对 \(F\) 任意，逐行有 \(F\ge U-[U-F]_+\)。因此把 (25) 左边换成 \(\sum_p F(N-p)\)，右边的 \(B\) 换成 \(B_F\)，仍成立。这里只多丢掉 \(N-p\le Q_*\) 的小素补数，至多 \(Q_*=o(M_N)\)，已吸收到误差中。特别地，只要影子使左边为零，便有
\[
 \mathcal J_{\mathcal P}/L+B_F\ge
   (4.39-3.544+A_{\rm bal}-o(1))M_N>1.06M_N .
 \tag{27}
\]
这是因为 \(B_F\ge0\)，两项费用之和至多为 \((\mathcal J_{\mathcal P}/L+B_F)/(1-4\ell/L)\)。这是对原条件 (23) 的定量反检验，并没有假定真表中到底有几对。

* 对素数子集或完全积性 \(h\)，双端权在左端完整枚举下对应 \(F(m)=P(m)h(m)h(N-m)\)。若有一端删点，原本 \(U=1\) 的大素数行会被收费。把 \(U\) 换成 \(hU\) 会破坏第 8.1 节在全体整数上的筛下界和最小因子分解。只改动 \(N/2\) 以上素数、\(0/2\) 随机权以及保留小模数全部双边整除统计的例子都在这一式之内。
* 对补数端带符号的假表取 \(F=f\)。即使所有真素数及素数幂丝毫未变，\(f(m)=-1\) 的合数仍会增加 (26) 的费用，哪怕 \(m\) 有很小的素因子，或 \(p\) 落在删去的端区间。故所有改动挤到 \(m>D=(1-o(1))N\) 也无济于事。误用 (24) 的确切位置是把实际费用等同为只数平衡半素数。
* 奇偶交换的零空间方向、常数缺口的对偶扰动只要实现了带权配对和为零，都受上述逐行证明约束。对没有让和为零的抽象方向不声称必有 (27)。反射空间维数和矩阵的特征值刻画不参与估计。
* 若影子模型取带对数的权，须将左端素数上的实际权也完整吸入 \(F(N-p)\)，保持原本为零的和。左端真素数幂的 \(O(\sqrt X L^{O(1)})\) 总贡献可以单列，前提是所用权满足这一界。式 (27) 对左端 \(o(M_N)\) 也成立。局部参数 \(z_*,Q_*\) 和 \(\Omega\)、\(P^-\) 全程保持每个实际整数的未加权真值。

不能声称 (22) 自己也会在只删除素补数的影子上失败。它完全不读这些行。起作用的是可由真整数分解独立证明的 (24)，与 (22) 共同形成可测试的 (23)。若把所有合数的费用换成配对数的差再定义假设，检验将失去独立内容。这里 (22) 保留逐组双侧误差，(24) 另有与配对存在性无关的上筛证明。

### 8.3　按素数模数逐个取绝对值的部分证明

**定理五。** 对任意固定 \(A,\varepsilon>0\)，在任意项数 \(H\) 的等差数列中有
\[
 \#\{N\in\mathcal N:\ 2\mid N,\ \mathcal J_{\mathcal P}(N)>X/L^A\}
   \ll_{A,\varepsilon} X^\varepsilon J\sqrt H .
 \tag{28}
\]
划分在本段预先固定。二进分组取 \(J=O(L)\)，例外为 \(O(X^\varepsilon\sqrt H)\)。逐 \(q\) 版即使在整个二进段中也有非平凡结论，例外为 \(O(X^{17/18+\varepsilon})\)，在 \(H\ge X^{8/9+\kappa}\) 的等差数列中也有密度一结论。由 (24) 这些也是 (23) 的例外上界。

只按有限或对数个区间分组时，(11) 的证明原样适用，最小素因子截点按各区间取，\(k=2,\dots,7\)。为处理 \(J\) 很大，证明如下。原式可先补入 \(q\mid N\) 的行，改动至多 \(O(X L^{O(1)}/z_*)\)，因每个这样的 \(q\) 只有 \(O(X/q)\) 个倍数。对素数幂及非互素的 \(d\)、去掉主特征互素条件、应用 (9) 所造成的误差均按第 4 节对**全部组的并集**估计。各组支撑互斥，不损 \(J\)。

小 \(d\le D=X^{1/2-\eta}\) 的非主特征部分要允许分组各取自己的符号，甚至依赖于 \(N\)。固定中心和符号后，在一个 \(Q\le q<2Q\) 的段上设 \(|v_q|\le1\)，令 \(F_v(qr)=v_q\)，只取 \(q\) 最小、\(r\ge q\) 的行，其他行为零。对 \(y\le X\)，有
\[
 \frac1{\phi(d)}\sum_{\substack{\chi\bmod d\\\chi\ne\chi_0}}
    \left|\sum_{m\le y} F_v(m)\chi(m)\right|
 \ll_\epsilon X^{1/2+\epsilon}(1+\sqrt{Q/d}).
 \tag{29}
\]
当 \(d=1\) 左端为空。以下给出截断细节。对 \(1\le\Omega(r)\le6\)，用 (10) 的生成函数展开为有限个素数变量 \(p_i\) 和幂 \(j_i\) 的和，\(\sum j_i\le6\)，每项为 \(r=\prod_i p_i^{j_i}\)。变量 \(p_i\) 先取 \(z_*\le p_i\le X\)。用 Perron 加入 \(p_i/(q-1/2)>1\) 及 \((\lfloor y\rfloor+1/2)/(q r)>1\)，前者实部 \(1/L\)，后者实部 \(1/2+\epsilon'\)，取高 \(X^{30}\)。各个相邻截断点的对数距离至少为 \(c/X\)，原有限和至多 \(X^7\) 项，插入截断的总误差是负幂次。各积分的绝对权只损对数。每个 \(j_i=1\) 的非主特征素数多项式由第 3 节上界为 \(O_\epsilon(X^\epsilon)\)，其余绝对收敛。余下的 \(q\) 多项式提取 \(Q^{-1/2}\) 后系数 \(u_q\) 一致有界，可能带有 \((q-1/2)\) 的虚幂。由特征正交，
\[
 \frac1{\phi(d)}\sum_{\chi\bmod d}
     \left|\sum_{q\sim Q}u_q\chi(q)\right|^2
 \le C Q(1+Q/d).
\]
这里 \(q\sim Q\) 仍只取素数。具体地，若外层变量 \(s=1/2+\epsilon'+it\)、内层变量 \(w_i=1/L+iv_i\)，则 \(p_i\) 的幂为 \(-j_i s+w_i\)，取 \(1/L<\epsilon'/2\)，虚部不超过 \(7X^{30}\)。系数 \(u_q=Q^{1/2}v_q q^{-s}(q-1/2)^{-\sum w_i}\) 与特征无关。用 Cauchy 并乘回外层 \(X^{1/2+\epsilon'}Q^{-1/2}\)，即得 (29)。分部求和时，先对每个实端点取特征平均，再对端点积分。加总全部 \(d,Q\)，即使逐 \(q\) 取绝对值，小 \(d\) 的非主特征误差总计也只需
\[
 \ll_\epsilon X^{1/2+\epsilon}(D+\sqrt{Q_*D})=O_\eta(X^{1-c_\eta}).
\]
选 \(\epsilon\) 远小于 \(\eta\)。

对于大 \(d>D\)，令 \(F_I\) 为组 \(I\) 的行指标。把 (5) 分别用于每组，再用 \(\sum_I\|F_I\|_2^2\le X\)。对组的绝对值和作 Cauchy 只需一个 \(J\) 因子，平方和上界为 \(J X^{2+\epsilon}(\sqrt H+H X^{-1/2+\eta})\)。令辅助指数足够小，得到 (28)。此处没有把 \(\mathcal J_{\mathcal P}\) 单边控制成粗合数的总个数，仍然保留了每组的真相关。

### 8.4　只按已经排除的素因子校正局部密度

对 \(q\nmid N\)，还可使用下列更适合有限区间的主项
\[
 S_{<q}^*(N)=2\,\frac q{q-1}
 \prod_{\substack{2<r<q\\r\mid N}}\frac r{r-1}
 \prod_{\substack{2<r<q\\r\nmid N}}\left(1-\frac1{(r-1)^2}\right),
 \tag{29a}
\]
乘积只遍历素数。若最小素因子为 \(q\)，则所有 \(r<q\) 的模 \(r\) 零类已排除。在约化剩余类的均匀模型下，\(r\mid N\) 时 \(N-m\) 自动不为零类，否则还要排除 \(N\) 所在的一类。将留下的比例与 \(1-1/r\) 相除，得到上式两类局部因子。在 \(q\) 本身，由 \(q\mid m,\ q\nmid N\) 得到 \(q/(q-1)\)。这里只用局部计算选择检验中心，没有假定同一个有限区间内各素数模数相互独立。

令 \(J_q^{\rm loc}\) 表示把 \(J_q\) 中的 \(\mathfrak S(N)\) 改为 (29a)，上标 \({\rm loc}\) 同样用于 (22)、(23)。一致地有
\[
 S_{<q}^*(N)=\mathfrak S(N)(1+O(1/q)).
\]
确实，\(N\) 的大于 \(q\) 的不同素因子至多 8 个，未整除 \(N\) 的素数尾由 \(\sum_{n\ge q}(n-1)^{-2}\) 控制，\(q\) 自己的修正比是 \((q-1)/(q-2)\)。各组行支撑互斥，所以
\[
 |\mathcal J_{\mathcal P}^{\rm loc}-\mathcal J_{\mathcal P}|
 \ll \mathfrak S(N) X^{7/8}.
 \tag{29b}
\]
因此 (23) 至 (28) 以及后文 (42) 的结论均可换用局部版本。这项修正是实验中观察到固定小 \(q\) 的偏差之后才加入的。保留原口径作为对照，未按中心选择较好的一个结果。

**一个带幂次节省的部分结论。** 固定 \(0<\rho<1/10\)，按二进区间分组，原口径与局部口径均有
\[
 \#\{N\in\mathcal N:\ 2\mid N,\ 
       \mathcal J_{\mathcal P}(N)>X^{1-\rho}\}
 \ll_{\varepsilon,\rho}
 X^{2\rho+\varepsilon}\big(\sqrt H+H X^{-1/2+\rho}\big).
 \tag{29c}
\]
在 (11) 中令 \(D=X^{1/2-\eta}\) 且 \(\rho<\eta<\min(1/2-4\rho,\rho+\varepsilon/4)\)。此处按二进段使用 (10) 而无需 (29)。小 \(d\) 项的三类误差至多为 \(X^{1-\eta+\epsilon'}\)、\(X^{1-(1/2-\eta)/4+\epsilon'}\)、\(X^{7/8+\epsilon'}\)。取 \(\epsilon'\) 足够小均为 \(o(X^{1-\rho})\)。大 \(d\) 的 (5) 除以阈值平方即得所写界。比如全二进段中，要求 \(\mathcal J_{\mathcal P}\le X^{.95}\) 的例外数为 \(O_\varepsilon(X^{.65+\varepsilon})\)。这是对偏差本身的部分结果，不能把相应的幂次节省套到单个例外上。

## 9　固定指数宽度的逐中心定理

第 7 节只消去了平方根附近一段随 \(X\) 变化的指数宽度。现在对振幅和宽度同阶的光滑权，可以消去**固定**指数宽度。第 10 节的应用另取中心有零点的权。为了给出可检查的常数依赖，极限次序是先选充分小的固定 \(\delta>0\)，再令 \(X\) 充分大，允许起点依赖 \(\delta\)。

**定理六。** 设 \(0<\eta<1/2,\ \eta\le u_0\le1-\eta\)，取固定 \(\phi\in C_c^\infty((-1,1))\)。定义
\[
 f_\delta(x)=\delta\phi((x-u_0)/\delta),\qquad
 0<c<3/2-\sqrt2 .
\]
对充分小的固定 \(\delta\) 和所有充分大的偶数 \(N\) 有
\[
 \boxed{\quad
 \sum_{p<N,\ p\ {\rm odd\ prime}}
   \left|\sum_{bd=N-p}\mu(d) f_\delta(\log b/L)\right|
 \ \ll_{\eta,\phi,c}\ \delta^c\, \mathfrak S(N)X/L^2 .
 \quad}\tag{30}
\]
这里允许 \(b,d=1\)。支集会使相关的端点项消失或变得很小。估计中隐常数与 \(\delta\) 无关。不能把外面的绝对值分给每一个 \(b\)。

### 9.1　去掉异常大的光滑部分

令
\[
 \alpha=\frac{\eta}{2000(1+\log(1/\delta))},\quad
 z_2=X^\alpha,\quad U_2=\log z_2,\quad W=\delta L,\quad
 \rho(h)=h/\varphi(h).
\]
取 \(\delta<\eta/8\)，足够小使 \(\delta<\alpha\)。把 \(m=N-p=s v\) 按是否含不大于 \(z_2\) 的素因子分解，\(s\) 收集这些素数的完整幂，\(P^-(v)>z_2\)。删 \(p\le X^{.01}\) 或 \(p\mid N\) 只损 \(O(X^{.1})\)。若某 \(q\le z_2\) 的完整幂超过 \(X^{\eta/8}\)，则只须计算 \(q\) 的第一个超过此界的幂的倍数，用除数上界可将总损失控制到 \(X^{1-\eta/8+\alpha+o(1)}\)。

对其余 \(s>X^{\eta/4}\) 的行，逐个选取完整幂直到乘积 \(h\) 首次超过 \(X^{\eta/8}\)。有
\(X^{\eta/8}<h\le X^{\eta/4},\ (h,m/h)=1,\ P^+(h)\le z_2\)。
用 \(\phi\) 的 Fourier 反演，原内和模长至多
\[
 \frac{\delta}{2\pi}\int |\widehat\phi(t)|G_{t/\delta}(m)\,dt,
 \qquad
 G_T(m)=\prod_{q\mid m}\min(2,|T|\log q/L).
\]
这里所有 \(q\) 为素数。先处理 \(|T|\le .005L\)。在互素分解下 \(G_T(m)=G_T(h)G_T(m/h)\)。对固定的 \(h\)，用第 6.1 节无标记的筛，给出
\[
 \sum_{\substack{p=N-hn>X^{.01},\ p\ {\rm prime}\\(p,N)=1}}G_T(n)
 \ll \frac{\mathfrak S(N) X}{\varphi(h)L^2}(1+|T|)^2.
 \tag{31}
\]
求和取 \(n\ge1\)。若 \((h,N)>1\) 则和为空。为核对一致性，取 \(z_0=X^{.01/(1+|T|)}\ge2\)，固定 \(h\) 后，粗因子 \(d\le\sqrt{X/h}\)，剩余长度 \(X/(hd)\ge\sqrt{X/h}\ge X^{7/16}\)，原筛的取整项可吸收。对 \(q\mid h\) 保留 \(n\) 的权，不因外部已选 \(h\) 而再次删掉小素数，因此局部修正乘积只需 \(O(\rho(h))\)。在扩大计数前已经利用了 \(h\) 是完整素数幂的乘积。

Rankin 取 \(1/\log z_2\)，有
\[
 \sum_{\substack{h>X^{\eta/8}\\P^+(h)\le z_2}}
       \frac{G_T(h)}{\varphi(h)}
 \ll e^{-\eta/(8\alpha)}(1+|T|)^2.
 \tag{32}
\]
确实，高次素数幂及 \(1/(q-1)\) 与 \(1/q\) 的差只贡献有界因子，\(\sum_{q\le z_2}(q^{1/U_2}-1)/q=O(1)\)。把一次项按 \(\log q\le L/(1+|T|)\) 与否分开，第一部分利用 \(\sum_{q\le y}\log q/q\ll\log y\)，第二部分用 Mertens 公式，得到
\[
 \sum_{q\le z_2}\frac{\min(2,|T|\log q/L)}q
 \le 2\log(1+|T|)+O(1).
\]
结合 (31)、(32)，再对 \(t\) 积分，代价为
\(O_\phi(\delta^{-3}e^{-\eta/(8\alpha)}\mathfrak S(N)X/L^2)\)。
对 \(|T|>.005 L\) 可在选取 \(h\) 之前直接用 \(G_T(m)\le\tau(m)\) 及全部整数的除数和 \(O(XL)\)，由 Fourier 快速衰减，对每个固定 \(\delta\) 贡献 \(O_{\delta,\phi}(X/L^{10})\)。所以大光滑部分满足 (30) 并有充足余量。

### 9.2　固定宽度下的筛与 Fourier 权

在 \(s\le X^{\eta/4}\) 上，记
\[
 w_s(y)=\delta\sum_{h|s}\mu(h)\phi((y-\log h)/W).
\]
写 \(d=he,\ b=(s/h)k,\ ek=v\)，先对 \(e,k\) 取三角不等式，剩下 \(|w_s(\log(sk)-u_0 L)|\)。有贡献时 \(k\ge X^{5\eta/8}\) 且 \(X/(sk)\ge X^{5\eta/8}\)。固定 \(s,k\)，同时筛 \(e\) 粗和 \(N-ske\) 素，筛至 \(z_2\)，在第 6.1 节取 \(D_0=X^{\eta/16}\)，给出上界
\[
 \ll \frac{\mathfrak S(N)\rho(s) X}{s k U_2^2}.
\]
这里若 \((sk,N)>1\)，则余行为空，因已删 \(p\mid N\)。同时 \(k\) 无小于等于 \(z_2\) 的素因子，局部修正只来自 \(N,s\)，取整项 \(O(X^{\eta/8}L^2)\) 可吸收。单独筛粗 \(k\) 时，对任一区间，计数上界为区间长度的 \(O(1/U_2)\) 加 \(O(X^{\eta/8}L^2)\)。由分层积分应用于非负权，区间计数误差乘权的上确界和总变差即可。这也可用非负阶梯函数逼近，逐层计算上水平集的区间数证明。权 \(|w_s(\log(sk)-u_0 L)|/k\) 的上确界与总变差之和为 \(O_\phi(\tau(s)X^{-5\eta/8})\)。因此剩余总量至多
\[
 \ll_\phi X^{1-\eta/3}
  +\frac{\mathfrak S(N) X}{U_2^3}
    \sum_{\substack{s\le X^{\eta/4}\\P^+(s)\le z_2}}
      \frac{\rho(s)}s\int_{-2L}^{2L}|w_s(y)|\,dy .
 \tag{33}
\]

取很小的固定 \(\nu>0\)，令 \(W_0=\delta^\nu W,\ A_0=U_2/W_0\)。在
\[
 w_s(y)=\frac{\delta}{2\pi}\int_{\mathbb R}
    \widehat\phi(t)e^{ity/W}\prod_{q\mid s}(1-q^{-it/W})dt
\]
中分出 \(|t|>\delta^{-\nu}\)。由 (32) 的无截尾欧拉积估计，
\(\sum_{P^+(s)\le z_2}\rho(s)G_{t/\delta}(s)/s\ll (1+|t|/\delta)^2\)。
故这一部分在 (33) 的调和积分中为 \(O_{A,\nu,\phi}(L\delta^A)\)，\(A\) 可以任取。

对低频部分取逐素数的倾斜权
\[
 r(q)=
 \begin{cases}
 W_0/\log q,&\log q\le W_0,\\
 1/\sqrt2,&W_0<\log q\le U_2 .
 \end{cases}
 \qquad r(s)=\prod_{q\mid s}r(q).
\]
Cauchy 的两个积分分别加权 \(r(s)^{-1}\) 和 \(r(s)\)。第一个用区间长度及欧拉积，至多
\[
 \ll L\prod_{q\le z_2}\left(1+\frac{q}{(q-1)^2r(q)}\right)
 \ll L A_0^{\sqrt2}.
\]
第二个用 \(y\) 上的 Plancherel 和扩展到所有光滑 \(s\)，至多
\[
 \ll \delta^2 W\int_{|t|\le\delta^{-\nu}}|\widehat\phi(t)|^2
      \prod_{q\le z_2}
        \left(1+\frac{q r(q)|1-q^{-it/W}|^2}{(q-1)^2}\right)dt
 \ll_\phi \delta^2 W A_0^{\sqrt2}.
\]
最后一个不等式中，小 \(q\) 处 \(r(q)|1-q^{-it/W}|^2\le\log q/W_0\)。大 \(q\) 处需
\[
 \sum_{e^{W_0}<q\le e^{U_2}}\cos(t\log q/W)/q\ge -O(1).
\]
与第 7.2 节相同，左边等于
\(\log|\zeta(1+1/U_2+it/W)/\zeta(1+1/W_0+it/W)|+O(1)\)。
固定 \(\delta\) 而 \(X\) 足够大时两点都在极点附近。由于 \(U_2\ge W_0\)，该比值的模有绝对正下界。

两因子开方后为 \(O_\phi(\delta\sqrt{LW}A_0^{\sqrt2})\)。代入 (33)，相对于 \(\mathfrak S(N)X/L^2\) 的费用至多
\[
 O_{\phi,\nu}\big(
   \delta^{3/2-(1+\nu)\sqrt2}\alpha^{\sqrt2-3}
       +\delta^{10}\alpha^{-3}\big).
\]
先令 \(\nu\) 足够小，再用 \(\alpha^{-1}=O_\eta(1+\log(1/\delta))\)，即得 (30)。

## 10　版本 B′　只计平方自由合数，模数上限严格低于平方根

以下把定理六转成一条只有正计数的分布问题。此处采用 \(\mu*\log\) 的理由是它给出可证的固定指数宽度消除和逐 \(b\) 的真合数计数，完全合并为一个带符号总和会丢掉这两项检验。主推的第 8 节不依赖这种处理来取得条件下界。

令 \(Y=\sqrt X,\ V=X^{1/2-\delta/2}\)，其中 \(0<\delta\) 是一个充分小的固定常数。对 \(1\le b\le V,\ (b,N)=1\) 定义
\[
 Z_b(N)=\#\{d>1:\ \mu(d)=1,\ N-bd\ {\rm 为奇素数}\},
\]
\[
 A_b(N)=\frac{\pi(N)}{\varphi(b)}
      \prod_{q\mid b}\left(1-\frac1{q^2}\right)
      \prod_{q\nmid bN}\left(1-\frac1{q(q-1)}\right),
 \qquad
 \mathcal T_\delta(N)=
 \sum_{\substack{b\le V\\(b,N)=1}}\log(Y/b)\,|2Z_b(N)-A_b(N)|.
 \tag{34}
\]
乘积遍历素数。被计数的 \(d\) 自动为至少含两个不同素因子的平方自由合数，故 \(b=1\) 也不读任何素补数。基准 \(A_b\) 只用单端 \(\pi(N)\) 和局部因子。检验对象为真实素数等差数列在商的一个可明确列举的子集上的偏差。

**定理七。** 固定 \(0<c<3/2-\sqrt2\)。在上述参数次序下，对每个充分大的偶数
\[
 R(N)\ \ge\ (1-O_c(\delta^c)-o_\delta(1))M_N-\mathcal T_\delta(N)/L.
 \tag{35}
\]
因此存在固定 \(\sigma>0\)，只需 (34) 的 \(b\le X^{1/2-\sigma}\) 版本满足
\(\mathcal T_{2\sigma}(N)\le .90 M_N L\)，便有 \(R(N)\ge .05 M_N\)。
这不提供 \(\sigma=.01\) 的有效保证。数值中用该值检验分布，不把未知隐常数视为 1。

### 10.1　与普通平方自由分布的比较

记 \(Q_b\) 为 \(d\ge1,\ \mu^2(d)=1,\ N-bd\) 是奇素数的个数。定义 \(C_b^\circ\) 如第 7.3 节。逐项有
\[
 C_b^\circ=2 Z_b-Q_b+2\,1_{\{N-b\ {\rm 为奇素数}\}} .
 \tag{36}
\]
同时逐中心有
\[
 \sum_{\substack{b\le V\\(b,N)=1}}|Q_b-A_b|
       \ll_\delta X^{1-\delta/8}L^{O(1)}.
 \tag{37}
\]
证明用 \(\mu^2(d)=\sum_{k^2|d}\mu(k)\)，切在 \(K=X^{\delta/8}\)。大 \(k\) 计数总损失 \(\ll XL/K\)，因为每一对 \(b,k\) 只有 \(X/(b k^2)\) 以内的整数可用。其余项对 \(p\equiv N\bmod b k^2\) 使用 GRH，若 \((k,N)>1\) 则每项至多一个素数。将 \(\operatorname{Li}\) 换为 \(\pi(N)\) 以及删 \(p=2\) 也只需总误差 \(O(VK\sqrt X L^2)\)。连续主项延长至所有 \(k\)，利用
\(\varphi(bk^2)\ge\varphi(b)\varphi(k^2)\) 和 \(\sum_{k>K}1/\varphi(k^2)\ll 1/K\)，损失 \(\ll XL/K\)。后式由 \(1/\varphi(k^2)=1/(k\varphi(k))\) 和逐倍长段 \(\sum_{k\sim H}1/\varphi(k)\ll1\) 得出。剩下的欧拉乘积就是 (34)。式 (36) 用来证明 (37) 怎样作用于真素数计数，(34) 自身不使用 \(Q_b\)。

### 10.2　消去中央带

取固定光滑函数 \(0\le\chi\le1\)，支撑于 \((-1,1)\)，在 \([-1/2,1/2]\) 等于 1。令
\[
 W_c(m)=\sum_{bd=m}\mu(d)\log(b/Y)
      \chi\!\left(\frac{\log b/L-1/2}{\delta}\right).
\]
用 (30) 取 \(\phi(x)=x\chi(x)\)，得到
\[
 \sum_{p<N,\ p\ {\rm odd\ prime}} |W_c(N-p)|
       \ll_c \delta^c \mathfrak S(N)X/L .
 \tag{38}
\]
考虑 \(\Lambda(m)-W_c(m)\)，由第 7.3 节的恒等式，除 \(m=1\) 外，用 \(\log(b/Y)(1-\chi)\) 展开后只有 \(b\le V\) 和 \(b\ge X^{1/2+\delta/2}\) 两段。在大 \(b\) 段，\(d\le X^{1/2-\delta/2}\)，故第 6.2 节的分部求和及 (9) 仍给出主项 \(\mathfrak S(N)\operatorname{Li}(N)\)，误差 \(o_\delta(X/L)\)。具体地，权的总变差为 \(O(L)\)，当 \(m=N-t\ge X^{.9}\) 时 \(d\le X^{.3}\) 上有 \(1-\chi=1\)。对 (9) 中的对数减去 \(\log Y\) 只改变尾项。

在小 \(b\) 段，权非正，模长至多 \(\log(Y/b)\)。若 \((b,N)>1\)，则 \(p\mid N\)，按 \(p\) 计其约数至多 \(X^{o(1)}\) 项。其他 \(b\) 由 (36)、(37) 给出下界 \(-\mathcal T_\delta-o_\delta(X/L)\)。这里 \(d=1\) 的修正损失至多 \(2V\log Y\)，\(m=1\) 的 \(+\log Y\) 非负可弃。所以
\[
 \sum_{p<N,\ p\ {\rm odd\ prime}}(\Lambda-W_c)(N-p)
 \ \ge\ (1-o_\delta(1))M_N L-\mathcal T_\delta(N).
 \tag{39}
\]
这里的 \(\mathcal T_\delta\) 即使仅保留 \([2 Z_b-A_b]_+\) 也足够。本文使用双侧逐项检验。由 (38) 去中央带损失，扣真幂次再除 \(L\) 即得 (35)。

### 10.3　部分定理与带权表

取 \(F\) 为奇素数指标，在 (5) 中保留 \(d=1\)。利用 (36)、(37)，对任意固定 \(A,\varepsilon>0\)，有
\[
 \#\{N\in\mathcal N:\ 2\mid N,\ \mathcal T_\delta(N)>X/L^A\}
    \ll_{\delta,A,\varepsilon} X^\varepsilon\sqrt H .
 \tag{40}
\]
这是对 (34) 本身的独立证明，允许逐 \(b\) 取绝对值。对于全二进段，还可由 Davenport 得到 \(C_b^\circ\) 的无条件对数平均节省。本文的 (37)、(40) 按任务书使用 GRH。

为使整个输入也能对影子原样检验，对任意实补数权 \(F\) 令
\[
 D_F(N)=\sum_{p<N,\ p\ {\rm odd\ prime}}
     [\,\Lambda(N-p)-W_c(N-p)-L F(N-p)\,]_+ .
 \tag{41}
\]
真表 \(F=P\) 上可直接只数合数。若 \(m\) 是素数，只有 \(b=m\) 可能使 \(W_c\ne0\)，此时 \(\log m\le(1/2+\delta)L,\ |W_c|\le\delta L\)，故素数项的正部始终为零。\(m=1\) 项也为零。合数项由 (38) 和真幂次上界给出
\(D_P\ll_c\delta^c\mathfrak S(N)X/L+O(\sqrt X L^2)\)，这是每个中心都成立的部分结论。取充分小的固定 \(\delta\)，可令 \(D_P\le .04M_N L\)。

**完整输入 B′**　要求 \(\mathcal T_\delta+D_P\le .94M_N L\)。由 (39)、(41) 有 \(R\ge .05 M_N\)。由 (40) 这个输入也有任意等差数列上的平方根例外界。当把真表移植为使和为零的 \(F\) 时，仍在左端枚举全部奇素数，并将双端权合并进 \(F\)。于是 (39)、(41) 迫使 \(\mathcal T_\delta+D_F\ge(1-o(1))M_N L\)。若原影子含 \(p=2\) 的带权项且其贡献不可忽略，须在费用中另加 \(L[-F(N-2)]_+\)，真表无额外费用。完全积性扭曲改变的是真实的 \(\log b\)、\(\mu(d)\) 或两端的未加权枚举，不能保留 (38) 至 (41) 中全部等式和上界。带符号的负合数行不能再套用 \(D_P\) 的上界。与 (27) 一样，这个论证直接适用于所有能将和压到零的影子，不要求某一种构造。

**有效参数与无效常数的分界。** 在 (34)、(37)、(39)、(40) 中都可以固定 \(\delta=.02\)，所以 \(V=X^{.49}\) 的**完整条件** \(\mathcal T_{.02}+D_P\le .94 M_N L\) 确实充分。此处 (39) 只用大 \(b\) 的主项和小 \(b\) 的平方自由计数，并不依赖 (38) 中未知的隐常数。尚不能指定 \(\delta=.02\) 的是单靠 (38) 断言 \(D_P\le .04 M_N L\)，因而也不能在该指定参数下把条件删减为只要 \(\mathcal T_{.02}\le .90 M_N L\)。在指定参数下，已证的 (40) 控制 \(\mathcal T_{.02}\) 这个分量。把 \(\delta\) 取为充分小的固定正数时，才得到完整条件的平方根例外数。

## 11　稀疏中心上的额外部分情形

这里把 (7) 用到筛过的中心集本身。它不改变全称假设，只给出浓度不同于普通等差数列的又一类已证情形。

**定理八。** 在第 2 节的等差数列中，取任意指标集合 \(\mathcal A\subset\{0,\ldots,H-1\}\)。固定整数 \(s\ge2\)，若每个子集 \(E\subset\mathcal A\) 的加法能量满足
\[
 J_s(E):=\#\{j_1+\dots+j_s=j'_1+\dots+j'_s:\ j_i,j_i'\in E\}
            \le K |E|^s,
\]
那么对于 (1) 或第 8 节二进分组 (22)，超过 \(X/L^A\) 的例外数至多
\[
 \ll_{A,s,\epsilon} X^\epsilon K^{1/s}H^{1/(2s)}
 \tag{42}
\]
（只计指标在 \(\mathcal A\) 内的偶数）。这也适用于任意固定幂次对数个区间的分组，隐常数可依赖该幂次。

**证明。** 在第 4 节小 \(d\) 项逐中心处理完后，只需考察某个固定组及一个 \(b,d\) 矩形上的大 \(d\) 项。共有对数幂个选择，阈值相应少一个对数幂无妨。写
\[
 Z(\alpha)=\sum_{b\sim B,\ b\le X/D}(\log b)
       \sum_{\substack{d\sim Y\\d>D}}\mu(d)e(bd\alpha),
 \qquad BY\le X,\quad B\le X^{1/2+\eta}.
\]
这里 \(D=X^{1/2-\eta}\)，\(\eta\) 可按最终 \(\epsilon\) 任取足够小常数。因卷积另一端支撑在正整数，矩形的 \(bd>X\) 项自动不贡献。由 (7)，对任意长度 \(1/H\) 的弧 \(I\)，函数
\[
 P_a(\theta)=\frac1a\sum_{h=0}^{a-1}|Z((\theta+h)/a)|^2
\]
满足
\[
 \int_I P_a\ll X^{1+O(\eta)}/\sqrt H,\qquad \int_0^1P_a\ll X^{1+O(\eta)} .
\]
第二式直接由 \(Z\) 的系数模至多 \(\tau(m)L\)、支撑到 \(4X\) 得到。取 Fejér 核 \(F_H(\theta)=H^{-1}|\sum_{j<H}e(j\theta)|^2\) 及 \(V_H=2F_{2H}-F_H\)。后者在频率 \(|j|\le H\) 上的 Fourier 系数为 1，且
\[
 |V_H(\theta)|\ll H(1+H\|\theta\|)^{-2},
\]
其中 \(\|\theta\|\) 表示至最近整数的距离。由弧平均和分段求和，
\[
 \|P_a*V_H\|_\infty\ll X^{1+O(\eta)}\sqrt H,\qquad
 \|P_a*V_H\|_1\ll X^{1+O(\eta)}.
\]

取坏指标 \(E\) 每项的共轭相位 \(c_j\)，令 \(K_E(\theta)=\sum_{j\in E}c_j e(-j\theta)\)。对阈值 \(T=X/L^{O(1)}\)，卷积 Parseval 后用 Cauchy，有
\[
 (T|E|)^2\le X\int_0^1 P_a |K_E|^2
          = X\int_0^1(P_a*V_H)|K_E|^2
 \ll X^{2+O(\eta)}H^{1/(2s)}J_s(E)^{1/s}.
\]
相等处只用到 \(|K_E|^2\) 的频宽。最后一步为 Hölder、上面两个范数的插值和
\(\|K_E\|_{2s}^{2s}\le J_s(E)\)。代入子集的能量上界，除以 \(|E|\)，即可得到 (42)。

**平方中心。** 取全二进段中的 \(N=n^2\)，也可取任意固定次数 \(k\ge2\) 的 \(N=n^k\) 或固定正整数倍。每个非零差 \(h=n_1^k-n_2^k\) 有 \(O_\epsilon(X^\epsilon)\) 种表示，因为 \(n_1-n_2\mid h\)，固定差后正整数上的函数严格单调。零差单独数，得到 \(J_2(E)\ll X^\epsilon |E|^2\)。所以这类中心中例外至多 \(O(X^{1/4+\epsilon})\)。它对平方、立方给出密度一，对四次及以上不保证有用。即使中心是固定倍数的素数平方也可取子集使用。

**局部平方中心。** 若 \(N=(n_0+r t)^2,\ 0\le t<J_0,\ n_0\asymp\sqrt X\)，且全在本段，令 \(g=(2n_0,r)\)，公差可取 \(a=rg\)，数列容纳长度 \(H\ll1+n_0J_0/g\)。可只取实际最短的容纳长度。三项和相等时有
\[
 2n_0\Delta\!\sum t=-r\Delta\!\sum t^2 .
\]
由于 \(\Delta\sum t\) 是 \(r/g\) 的倍数且模至多 \(3r J_0^2/(2n_0)\)，固定一侧的三元组后，另一侧的和、平方和有 \(O(1+gJ_0^2/n_0)\) 种选择。固定和 \(S\) 及平方和 \(T\) 时，令 \(x=t_1-t_3,\ y=t_2-t_3\)，有 \(x^2-xy+y^2=(3T-S^2)/2\)。非零时表示数是 \(O_\epsilon(X^\epsilon)\)，可由 Eisenstein 整数环的范数除数界得到。该环按六角格最近点取整，余量长度小于 1，故是欧氏环。每个有理素因子上方至多两种不可约因子，单位共 6 个，范数为给定整数的元素都是该整数在环中的约数，得所需界。零时只有三项相等一解。故 (42) 给例外数
\[
 \ll_\epsilon X^\epsilon
       \min\big(H^{1/4},\,H^{1/6}(1+gJ_0^2/n_0)^{1/3}\big).
\]
例如 \(r=1,\ J_0\asymp X^{1/4}\) 时至多 \(O(X^{1/8+\epsilon})\)。所有这些例外结论依赖于**整组固定权**的 Fourier 估计，不能直接拿去替换 (40) 中每个 \(b\) 各取绝对值的估计。

## 12　另一种截短　把两个乘法因子都限制在固定幂次以上

第 6 节在 \(\gamma\) 固定时还可把 \(w\) 提高到一个固定幂次。该结论与第 10 节互有取舍。这里没有 \(b=1\)，也没有很小的 \(b\)，代价是模数上限略高于平方根。

取固定 \(0<\gamma\le .02,\ 0<\lambda<\gamma/100\)，\(w=X^\lambda\)。定义
\[
 \mathcal E_{\lambda,\gamma}=
  \sum_{\substack{1<a\le X^{1/2+\gamma}\\2\nmid a,\ P^+(a)>w}}
  (\log a)\left|\sum_{\substack{d>1,\ ad>X^{.9}\\
                    N-ad\ \mathrm{为奇素数}}}\mu(d)\right|.
\]
内层自动有 \(d>X^{.38}\)。对每个中心有
\[
 R(N)\ge\left(1-
 O_\gamma\!\left(\lambda+\lambda^{-2}e^{-\gamma/(12\lambda)}\right)
 -o_{\lambda,\gamma}(1)\right)M_N-\mathcal E_{\lambda,\gamma}/L.
 \tag{43}
\]
所以给定 \(\gamma\) 后可以取一个严格大于零的固定 \(\lambda\) 使系数任意接近 1。其部分证明沿用 (15)，在长度 \(H\) 的等差数列上例外数至多
\(O_\varepsilon(X^\varepsilon(\sqrt H+H X^{-1/2+\gamma}))\)，阈值可为任意固定 \(X/L^A\)。

**证明。** 沿用第 6.2 节 \(f,W\)。为避免用固定幂次的 Rankin 尾部去支付随 \(X\) 增长的对数，取 \(0\le\Phi\le1\) 为紧支撑光滑函数，在 \([0,\gamma/6]\) 等于 1，在 \([\gamma/3,\infty)\) 等于 0。唯一写成 \(a=k b\)，\(k\) 为 \(w\)-光滑部分，\(b\) 为 \(w\)-粗部分。令
\[
 J(a)=L f(\log b/L)\Phi(\log k/L),\qquad \widetilde W=\mu*J .
\]
则 \(0\le J(a)\le\log a\)，有权时 \(a\le X^{1/2+\gamma},\ P^+(a)>w\)。同样把 \(m=N-p=s v\) 写成光滑、粗部分的乘积，于是
\[
 \widetilde W(m)=
 L\left(\sum_{h|s}\mu(h)\Phi(\log(s/h)/L)\right)
  \left(\sum_{d|v}\mu(d) f(\log(v/d)/L)\right).
\]
当 \(s=1\)，它等于 \(W(m)\)。当 \(1<s\le X^{\gamma/6}\)，它为零。原来 \(W\) 在 \(s>1\) 上的总费用由 (17) 为 \(O_\gamma(\lambda\mathfrak S X/L)+o(X/L)\)。

剩下的 \(\widetilde W\) 由 Fourier 反演可按
\[
 \ll L\int |\widehat\Phi(t)|G_t(s)\tau(v)\,dt
\]
计费。删去 \(p\le X^{.01}\)、\(p\mid N\)，以及 \(q\le w\) 某个完整幂超过 \(X^{\gamma/12}\) 的行，代价至多 \(O(X^{1-\gamma/12+\lambda+o(1)}+X^{.1})\)。其余 \(s>X^{\gamma/6}\) 的行有一个由完整幂相乘得到的因子 \(h\)，\(X^{\gamma/12}<h\le X^{\gamma/6}\)。如 (31)，先提取 \(G_t(h)\)。设
\(\beta=\min(\lambda,.01/(1+|t|))\)，\(|t|\le .005L\)。对 \(m/h\) 的所有 \(q\le X^\beta\) 保留小权 \(|t|\log q/L\)。其余素因子对 \(G_t(s/h)\tau(v)\) 的贡献至多是 \(m/h\) 的 \(X^\beta\)-粗部分的约数个数。故同一筛法给出固定 \(h\) 的上界
\[
 \ll \frac{\mathfrak S(N) X}{\varphi(h)\beta^2 L^2}.
\]
外层用 (32) 中的 Rankin 估计，将指数换为 \(-\gamma/(12\lambda)\)，再用
\(\beta^{-2}\ll\lambda^{-2}(1+|t|)^2\) 与 \(\widehat\Phi\) 的衰减。更高频率直接用 \(\tau(m)\)，如第 9.1 节。这就证明 \(\widetilde W\) 在所余大光滑部分的总绝对费用
\[
 \ll_\gamma \lambda^{-2}e^{-\gamma/(12\lambda)}
              \mathfrak S(N) X/L +o_{\lambda,\gamma}(X/L).
\]
把第 6.2 节中 \(\sum_p W(N-p)\) 换为 \(\sum_p\widetilde W(N-p)\)。舍 \(d=1\) 的非负项和 \(ad\le X^{.9}\) 的 \(O(X^{.9}L^2)\) 损失，用 \(0\le J(a)\le\log a\) 即得 (43)。

## 13　哪些结论不能带走

* 第一轮的中位数或置换条件在题设背景中等价于配对存在，整条撤下。第二轮只主张已证明 (11)、(28)、(30)、(37)、(38)、(40)、(42) 等具体部分。没有证明任何关于真素数的渐近命题在公理系统中不可由哥德巴赫反推。影子只检验推理是否误用于非真表，不能解决这一逻辑问题。
* 只给出 (22) 或 (34) 而不带真实整数的剩余费用，会在删除素端的影子上失去分辨力。完整的输入是 (23) 或 (34) 加 (41) 的真表版本。对于不受影子改动的真表，这些额外费用已经由独立上界控制。并未把影子的修改量当作真表上的新假设。
* 对折半带逐个 \(b\) 提前取绝对值，(19)、(30) 的约数窗口和 Fourier 乘积就会消失。第 10 节仅对合并后的中央带给逐中心定理。将 \(\delta=.02\) 的实验直接解释成 (35) 的有效常数也不成立。
* 第 8、10 节的平均定理都允许孤立例外。把 \(H=1\) 代入不会排除例外。将这些例外在不同二进段或不同分组间当作独立事件相乘也没有依据。
* 保留真表上有用的交叉项之后才做均方是可行的。具体地，(7) 先在同一个加法频率上合并乘法直线，(22) 与 (34) 都先形成一条实际素数相关，(30) 则先在同一个整数上合并所有相关约数。这些顺序直接服务于下界。
* 所有数值证据、区间约定和复现方法另见同目录 U3_round2_checks_zh.md。它们独立于渐近误差项。本文中引述的外部结果只用于对应的标准工具和文献比较，未核对的文献不作为依据，未做优先权认定。

