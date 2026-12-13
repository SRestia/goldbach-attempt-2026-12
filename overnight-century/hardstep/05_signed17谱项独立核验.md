# signed 17 谱项独立核验

2026-12-13，新加坡。复核 [signed 17](../signed/17_平均模数与六除十一.md) 的 (17.3)–(17.7) 和指数换算。**通过。** 下列细节保证对谱参数趋零、非互素的 $\Delta,j$ 及所有公因子 $g$ 都一致。

## 输入及谱参数

Pascadi [期刊终稿](https://www.cambridge.org/core/journals/forum-of-mathematics-pi/article/large-sieve-inequalities-for-exceptional-maass-forms-and-the-greatest-prime-factor-of-n21/DC9B30CB4824955671C7B018C473863A) §3 的编号为定理 3.3、引理 3.4、命题 3.5、引理 3.8、3.9，依次对应作者稿 C、D、E、G、H。$\Gamma_0(q)$ 在无穷处取单位缩放矩阵，两端同尖点的底左项为 $q$ 的正倍数，$\mu(\infty)=1/q$。引理 3.8 的固定指标有 $(q,a)^{1/2}$，此处为 1。引理 3.9 后明言含例外谱，其连续谱权正是 $n^{ir}$，两种符号下都可用，固定端的 $a^{\pm ir}$ 模长为 1。对全纯谱用 $n^{-(k-1)/2}$，无需另补 $\sqrt n$。Cauchy 后每个 $K\ge2$ 的二进谱段在抽去
\[
 N^\epsilon(1+\sqrt a/q)^{1/2}(1+R/q)^{1/2}\|z\|_2
\]
后至多 $K^{2+\epsilon}(K^{-5/2}+ZK^{-3})$，可和。小实谱的 $1+|\log Z|$ 吸收到 $N^\epsilon$ 或 $1+Z+Z^{-2\theta}$。这里所有尺度和倒数只须被 $N$ 的固定幂控制。

为避免把 (3.19) 中随虚谱参数变化的界在靠近零时作强解释，直接对所有 $0\le r\le\theta=7/64$ 用 [Schläfli 公式](https://dlmf.nist.gov/10.9.E6) 和 [K 函数积分](https://dlmf.nist.gov/10.32.E9)。有
\[
 \frac{|J_{-2r}(x)-J_{2r}(x)|}{|\sin(\pi r)|}+|K_{2r}(x)|
 \ll 1+\int_1^\infty e^{-x e^t/4}e^{2\theta t}\,dt
 \ll_\theta 1+x^{-2\theta}.
\]
左边在零点取极限。第一项中振荡积分的差含 $O(r)$，另一积分的正弦比至多 2。因而整个小例外谱统一满足 (17.3)。若需明确 Bessel 变换的有限阶导数常数，固定归一化支撑后，已引各界对每个固定测试函数一致于尺度，按一致有界原理，此线性泛函族受某个有限阶光滑半范数控制。第 4 节紧支撑的三变量权作 Fourier 分离时，任一 $z$ 导数在 $x,y$ Fourier 频率上的绝对和因此足够。

## Selberg 合并及 (17.4)

基础恒等式可直接证明。在 $xy\equiv1\bmod C$ 上求 $\mathrm e_C(mx+ny)$ 的和，用 $C^{-1}\sum_{a\bmod C}\mathrm e_C(a(xy-1))$ 代入。先求 $x$ 得 $ay=-m\bmod C$，令 $d=(a,C)$，需 $d\mid m$。求 $y$ 的 $d$ 个提升再强迫 $d\mid n$，留下
\[
 \sum_{d\mid(m,n,C)}d\,S(1,mn/d^2;C/d).
\]
约定模 1 的和为 1。此即 [Harcos–Károlyi 所述 (2)](https://www.renyi.hu/~gharcos/selberg_identity.pdf#page=1)，不依赖该稿发表状态。

按其展开 (17.5) 前面的两重和。在单素数处，固定合并后的约数赋值 $k$，第一层约数赋值的区间端点为
$\max(0,k-d)$ 与 $\min(a,b,k,a+b-k)$，采用原稿字母。上端减下端等于
$\min(a,b,k,a+b-k,a+d-k,b+d-k,d,a+b+d-2k)$，对 $a,d$ 对称。故两重和相等，在 $c,\Delta,C$ 上按公共倍数作 Möbius 反演正给 (17.5)。

固定 $u\mid c$ 及 $v$ 后，写 $\Delta=uvD,\ j=vJ'$，于是 $n=DJ'$，新模数为 $C'=C/(uv)$，新水平 $Q/(Q,v)$。没有别的互素条件，每个 $C'$ 恰取一次。$n$ 的二进尺度为 $MJ/(uv^2)$，非空时至少为常数，必要时拆成有界个二进区间。$n$ 一侧大筛项不增，固定指标一侧的平方根损失至多 $\sqrt{(Q,v)}$。按 $n$ 收集的二范数用约数界。再核
\[
 \sum_v\|X_{uv\mid}\|_2^2\ll N^{o(1)}\|X\|_2^2,\quad
 \sum_v(Q,v)\|Y_{v\mid}\|_2^2
 \le\sum_{j\asymp J}\sum_{v\mid j}(Q,v)
 \ll J\tau(Q)\log(2+J),
\]
得 (17.4)，含 $\Delta,j$ 任意非零符号。

## (17.7) 与指数

Cauchy 后确可删 $(s,N)=1$，因 $b_s$ 已消去，$(c,Q)=1$ 由 $(t_i,N)=1$ 保持。$C=sQ$，即便 $s,Q$ 不互素也恰对应 $(d,s t_1t_2)=1$。振幅 $A/C$ 与外面 $AS$ 及 $A^2B^2$ 分母合计留下 $1/(ST^2)$ 乘 $S(c\Delta,j;C)/C$。对角是 $O(H/T)$。零频中 $g$ 必须最后回到 $\Delta=h_1u_2-h_2u_1$ 已固定的求和，原稿保留 $(g,\Delta)$ 后可得 $H^2/(ST^2)$。

非零频对每个 $g$，只给 $h_i$ 上界时
\[
 \sum_{(t_1,t_2)=g}\|X\|_2^2
 \ll N^{O(\epsilon)+o(1)}(1+Hg/T) M_* M .
\]
这是因为同一差的解步长为 $(u_1,u_2)$，两个乘积都非零，给定其一后另一个至多 $O(M)$ 种。再乘 $T/g$ 作 Cauchy 后的根号外因子，得到
$HT^2g^{-2}\sqrt{1+Hg/T}\sqrt{M/M_*}$。结合
$J_*=BT/(gA)$ 及 $cM_*J_* /(SQ)^2\asymp cH/(AB)$，缩短两个盒得到的指数成本分别为 $(M/M_*)^{1/2-\theta}$ 和 $(J/J_*)^{1/2-\theta}$，均可接受。$g$ 剩下 $g^{-2}g^{-1/2}\sqrt{1+Hg/T}\sqrt g\ll g^{-3/2}$。故 (17.7) 成立。

末项一般指数为
\[
 \lambda+\frac{\beta+\nu-\alpha}2-\beta+\nu
 +(1/4-\nu)_++(\lambda+\beta-\alpha)_+/2 .
\]
在 $\alpha,\beta\ge1/2-o(1)$ 时等于 $\alpha/2+3\beta/2+3\nu/2-3/2+(1/4-\nu)_++o(1)$。代入 $\nu=\beta/2$ 为 $(2\alpha+9\beta-6)/4+o(1)$。由 $5\alpha+2\beta\le4-\sigma,\ \alpha\ge\beta$ 另得 $\beta/2-2\lambda\ge\sigma/2+o(1)$，能覆盖小变量累加。没有窗口内变量时，长游离整数指数超过 $\beta-\lambda-\tau-o(1)$，减去 $\alpha/2+\lambda$ 后至少 $\sigma/2-\tau+o(1)$。同指数下 $\alpha=\beta$ 的门槛确为 $6/11$，$\beta=1/2$ 时为 $3/5$。此核验不额外给出真素数端的类似估计。
