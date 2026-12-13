# 只在合数补数上取样的方差与高阶矩

## 结论及边界

按任务书把 GRH 当作给定输入。下面给出一个有条件的逐点下界。额外条件是一个全区间高阶矩上界，可以进一步只对无重复指标的带符号和作单侧假设。前半篇是较短的四阶方案，后半篇通过重新分组得到三阶方案。两个方案的高阶条件都没有证明。本文没有证明仅凭 GRH 即可解决二元哥德巴赫问题。

记 $X$ 为趋于无穷的二次幂，$I_X$ 为 $(X/2,X]$ 中的偶数，$L=\log X$，并设

$$
Y=\lfloor X^{1/3}\rfloor,\quad U=\lfloor X/Y\rfloor,
\quad Q=\lfloor X^{4/9}\rfloor,\quad e(t)=\exp(2\pi i t).
$$

用 $X^{o(1)}$ 吸收固定次对数和除数界。所用的 GRH 输入是对于模 $q\le X$ 的任意 Dirichlet 特征，统一有

$$
\sum_{n\le z}\Lambda(n)\chi(n)
=1_{\chi=\chi_0}z+O(\sqrt X L^2),\qquad 1\le z\le X.
$$

由特征正交得到既约进程的相同绝对误差。非既约进程中有贡献的素数幂只能来自模数的素因子，总重 $O(L^2)$。这是本文采用的 GRH 标准推论，未另查外部来源。

定义

$$
\begin{aligned}
c_q(n)&=\sum_{a\bmod q}^{*}e(an/q)
=\sum_{d\mid(q,n)}d\mu(q/d),\\
B_Q(n)&=\sum_{q\le Q}\frac{\mu(q)}{\varphi(q)}c_q(n),\\
R(n)&=1_{1\le n\le X}(\Lambda(n)-B_Q(n)),\\
a_0(m)&=1_{m\ge2},\\
a_1(m)&=\log m-\sum_{d\mid m,\ d\le Y}\Lambda(d)
=\sum_{d\mid m,\ d>Y}\Lambda(d)\qquad(m\ge1).
\end{aligned}
$$

这里 $B_Q$ 在全体整数上按有限和定义。$R$ 在 $[1,X]$ 外直接置零，不在非正整数处调用 $\Lambda$。两个 $a_j(1)$ 都为零，且 $a_1(m)=0$ 对所有 $m\le Y$ 成立。定义

$$
E_{j,k}(N)=\sum_{1\le m\le X/k} a_j(m) R(N-km),\qquad
V_N=\sum_{Y<k\le U}k\sum_{j=0}^1|E_{j,k}(N)|^2.
$$

所有检测到的 $N-km$ 的补数 $km$ 都有 $k,m>1$。权 $a_1$ 只需 $\log$ 和不超过 $Y$ 的素数幂信息。对 $N\in I_X$，仅改变 $N$ 的配对中较大的素数端点的权重，对 $V_N$ 完全没有影响。

本文证明以下三项。

1. 仅用给定 GRH 可得 $\sum_{N\in I_X}V_N\ll X^{8/3+o(1)}$。
2. 对每个 $N\in I_X$，有

$$
\sum_{p+p'=N}\log p\log p'
=N\mathfrak S(N)+O\left(X^{17/18+o(1)}+L^{3/2}\sqrt{V_N}\right),
\tag{1}
$$

其中求和按有序素数对，$\mathfrak S(N)\ge c_0>0$。因此 $V_N\le X^2/L^4$ 已足以给出正下界。这个充分条件有至多 $X^{2/3+o(1)}$ 个例外。

3. 若存在固定 $\eta>0$，使所有充分大的 $X$ 满足

$$
\sum_{N\in I_X} V_N^4\ll X^{8-\eta},\tag{H}
$$

则对全部充分大的偶数 $N$，有序素数配对数至少为 $c N/(\log N)^2$，其中 $c>0$ 为绝对常数。下文会把 (H) 换成只对无重复指标项的单侧假设。

一个能借助第 1 项导出 (H) 的分布假设是

$$
\sum_{N\in I_X}V_N^4
\ll X^{1+1/6}\left(\frac1X\sum_{N\in I_X}V_N\right)^4.\tag{C}
$$

它允许归一化四阶矩增长到 $X^{1/6}$。代入第 1 项，右边为 $X^{47/6+o(1)}$。这说明所需的平均到逐点的提升有多少余量。这里没有证明 (C)。

## 逐点不等式

对 $1\le n\le X$ 有 $|B_Q(n)|\le X^{o(1)}$。事实上

$$
|B_Q(n)|\le \sum_{d\mid n,\ d\le Q}d\sum_{r\le Q/d}\frac{1}{\varphi(dr)}
\le X^{o(1)}
$$

由除数界和 $s/\varphi(s)\le\tau(s)$ 即得。此处 $n>0$ 不可省略。

先把一个素数端截为 $\Lambda_{>Y}(n)=1_{n>Y}\Lambda(n)$。考虑

$$
G(N)=\sum_{1\le n<N}\Lambda_{>Y}(n)\Lambda(N-n).
$$

当另一端替换成 $B_Q(N-n)$ 时，去掉 $n>Y$ 的限制只引入 $O(Y X^{o(1)})$。对每个平方自由 $q\le Q$，由进程 GRH 估计，

$$
\sum_{n<N}\Lambda(n)c_q(N-n)
=N\sum_{d\mid q}\frac{d\mu(q/d)1_{(d,N)=1}}{\varphi(d)}
+O\big(\sqrt X L^2\sigma(q)\big).
$$

主项中的除数和按素数相乘，等于 $\mu(q)c_q(N)/\varphi(q)$。乘上 $\mu(q)/\varphi(q)$ 并求和，得到

$$
N\sum_{q\le Q}\frac{\mu(q)^2 c_q(N)}{\varphi(q)^2}
+O\big(\sqrt X Q X^{o(1)}+Y X^{o(1)}\big).
$$

余下无穷尾部的绝对值在乘 $N$ 前至多为

$$
Q^{-1/2}\prod_p\left(1+\frac{\sqrt p\,|c_p(N)|}{(p-1)^2}\right)
\le Q^{-1/2}X^{o(1)}.
$$

对 $p\nmid N$，乘积因子为 $1+O(p^{-3/2})$。对 $p\mid N$，各因子有统一常数上界且不同素因子数为 $o(\log X)$。因此无穷和为

$$
\mathfrak S(N)=2\prod_{p>2}(1-(p-1)^{-2})
\prod_{p\mid N,\ p>2}\frac{p-1}{p-2}\ge c_0>0.
$$

剩余项用精确恒等式 $a_1=1*\Lambda_{>Y}$，因而 $\mu*a_1=\Lambda_{>Y}$，得到

$$
G(N)-\sum_{n<N}\Lambda_{>Y}(n)B_Q(N-n)
=\sum_{k\le U}\mu(k)\sum_{m\le X/k}a_1(m)R(N-km).
\tag{2}
$$

这里的 $1$ 是恒等于一的算术函数，星号为 Dirichlet 卷积。$k>U$ 时 $m\le Y$，没有贡献。$k>Y$ 部分由柯西不等式至多为 $O(\sqrt{L V_N})$。

对于 $k\le Y$，需要下列进程估计。对 $1\le t\le Q$，在 $m\ge1$ 的任意初段中，

$$
\left|\sum_{m\le H} R(N-tm)\right|
\ll (\sqrt X+Q)X^{o(1)}.\tag{3}
$$

证明时先截到 $m\le(N-1)/t$，记实际项数为 $h$。真实 $\Lambda$ 在该进程上的主项为 $h\rho_N(t)$，其中 $\rho_N(t)=1_{(t,N)=1}t/\varphi(t)$。$B_Q$ 的每个 $c_q$ 用除数公式展开，$d\mid N-tm$ 的解数是

$$
h\frac{(t,d)}{d}1_{(t,d)\mid N}+O(1).
$$

所以总余项 $\ll\sum_{q\le Q}\sigma(q)/\varphi(q)\le QX^{o(1)}$。主项等于沿进程取完整周期平均。在 $c_q$ 的指数展开中，只有 $q\mid t$ 的频率留下，故当 $t\le Q$ 时每项平均为

$$
\sum_{q\mid t}\frac{\mu(q)c_q(N)}{\varphi(q)}
=\rho_N(t).
$$

这证明了 (3)。

展开 $a_1(m)=\log m-\sum_{e\mid m,e\le Y}\Lambda(e)$。$\log m$ 部分用 (3) 加分部求和。在第二部分令 $t=ke$，合并后的系数

$$
b_t=-\sum_{ke=t,\ k,e\le Y}\mu(k)\Lambda(e)
\quad\text{满足}\quad |b_t|\le\sum_{e\mid t}\Lambda(e)=\log t.
$$

其中 $t\le Q$ 仍用 (3)，连同对数项总共 $\ll Q(\sqrt X+Q)X^{o(1)}$。当 $Q<t\le Y^2$ 时，把 $m=e\ell$ 中 $\ell=1$ 的项剥离，绝对值总共 $\le Y^2X^{o(1)}$。由于 $Y<Q<Y^2\le U$，余下的总和为

$$
\sum_{Q<t\le Y^2} b_t E_{0,t}(N),
$$

它的绝对值不超过 $\sqrt{V_N}(\sum_{t\le U}(\log t)^2/t)^{1/2}\ll L^{3/2}\sqrt{V_N}$。这样就将 $ke>Q$ 的大模数移入了同一方差。

合并误差得到 (1)，因为 $\sqrt X Q=X^{17/18+o(1)}$，$NQ^{-1/2}\ll X^{7/9}$，去掉素数幂以及补回 $n\le Y$ 的素数项只需要 $O((\sqrt X+Y)L^3)$。由非负性和 (H) 得 $\sqrt{V_N}\ll X^{1-\eta/8}$。再用 $\log p\log p'\le L^2$ 即得逐点严格下界。

## 对中心平均的证明

记 $\widehat R(\alpha)=\sum_nR(n)e(n\alpha)$。将对 $N$ 的求和扩大至全体整数，Parseval 给出

$$
\sum_{N\in I_X} V_N\le\int_0^1|\widehat R(\alpha)|^2 B(\alpha)\,d\alpha,
\quad
B(\alpha)=\sum_{Y<k\le U}k\sum_{j=0}^1
\left|\sum_{m\le X/k}a_j(m)e(km\alpha)\right|^2.
$$

由 $|B_Q(n)|\le X^{o(1)}$ 得 $\int|\widehat R|^2\le X^{1+o(1)}$。

对 $k$ 分成 $K<k\le\min(2K,U)$ 的块，从 $K=Y$ 开始倍增，令 $M=\lfloor X/K\rfloor$。展开平方后固定 $m,m'$，对 $k$ 的范围是一个区间。加权几何和给出每块的上界

$$
\ll K M L^2\left(K+\sum_{1\le h\le M}\min(K,\|h\alpha\|^{-1})\right),\tag{4}
$$

其中 $\|x\|$ 表示距最近整数的距离，遇到零时使用上界 $K$。

取 $P=\lceil 10X/Y\rceil$。由有理逼近可取 $(a,q)=1$，$1\le q\le P$，$\alpha=a/q+\beta$，$|\beta|\le1/(qP)$，频率按模一理解。

若 $q>Y$，把 $h$ 分成长度不超过 $\lfloor q/2\rfloor$ 的块。每块中 $h\alpha$ 彼此相距至少 $1/(2q)$。故 (4) 里的和为 $O((M/q+1)(K+qL))$，从而

$$
B(\alpha)\ll X^2L^4/Y.
$$

此处用到了 $K,M\le X/Y$、$q\le P$ 和 $KM\le X$。因此小弧贡献总共 $\ll X^{3+o(1)}/Y$。

若 $q\le Y$，则 $M|\beta|\le1/(10q)$。对于 $q\nmid h$，按模 $q$ 分组，(4) 里这一部分总和 $\ll(M+q)L$。对于 $h=qr$，总和至多

$$
\min\left(KM/q,\frac{L+1}{q|\beta|}\right).
$$

当 $\beta=0$ 取第一项。由 $q(1+X|\beta|)\le 2Y$，可得

$$
B(\alpha)\ll\frac{X^2L^4}{q(1+X|\beta|)}.\tag{5}
$$

在这些主弧上还有

$$
|\widehat R(a/q+\beta)|\le X^{o(1)}\sqrt{qX}\,(1+X|\beta|).\tag{6}
$$

证明 (6) 时在既约剩余类上用乘法特征展开 $e(an/q)$，其系数平方模之和为一，主特征系数为 $\mu(q)/\varphi(q)$。因此由 GRH 和柯西不等式，对所有初段统一有

$$
\sum_{n\le z}\Lambda(n)e(an/q)=\frac{\mu(q)}{\varphi(q)}\lfloor z\rfloor
+O(\sqrt{qX}L^2).
$$

非既约项已包含在误差中。再对 $e(n\beta)$ 分部求和，主项恰好被 $B_Q$ 中频率 $-a/q$ 的项消去。

对于 $B_Q$ 其余频率，分母按 $H\le r<2H$ 分组。不同频率间距至少 $1/(4H^2)$，它们与 $-a/q$ 的距离至少 $1/(2qH)$。由于 $Q/P=o(1)$，加上 $\beta$ 后，后一个下界至多损失常数倍。每项系数 $\le H^{-1}X^{o(1)}$。据几何和及间距，每组的总贡献

$$
\ll H^{-1}X^{o(1)}(qH+H^2 L).
$$

合并得 $\ll QX^{o(1)}$，可放入 (6) 的右侧。

将 (5)、(6) 相乘后积分并对主弧求和，得到

$$
\ll X^{3+o(1)}\sum_{q\le Y}\varphi(q)
\int_{|\beta|\le1/(qP)}(1+X|\beta|)\,d\beta
\ll X^{2+o(1)}Y^2.
$$

这和小弧贡献在 $Y=\lfloor X^{1/3}\rfloor$ 时均为 $X^{8/3+o(1)}$。

## 去掉重复指标的高阶条件

对每个固定 $N$ 写

$$
v_m(k,j)=\sqrt{k}\,a_j(m)R(N-km)1_{km\le X},
\quad Y<k\le U,\quad j=0,1,\quad 2\le m\le U.
$$

它们是实向量，并满足 $V_N=\|\sum_m v_m\|_2^2$。令 $T_N$ 为下式

$$
\sum_{k_1,\ldots,k_4}\sum_{j_1,\ldots,j_4}\sum_{m_1,\ldots,m_8}
\prod_{i=1}^{4}v_{m_{2i-1}}(k_i,j_i)v_{m_{2i}}(k_i,j_i)
$$

中 $k_1,\ldots,k_4$ 两两不同、$m_1,\ldots,m_8$ 两两不同的项之和。只在各自的指标组内要求不同，未要求 $k_i m_j$ 两两不同。一个充分条件为

$$
\sum_{N\in I_X}T_N\le C X^{8-\eta}
\qquad(\eta>0).\tag{H'}
$$

此式保留符号，既不要求每个中心的估计，也不要求每组系数的绝对值上界。以下验证从 (H') 到 (H) 的推论。

由 $|a_j|\le L$ 和 $|R|\le X^{o(1)}$ 可取 $D_*=X^{5/3+o(1)}$，使对每个 $N$ 同时有

$$
\sum_m\|v_m\|_2^2\le D_*,\qquad
\max_{k}\sum_j\left|\sum_m v_m(k,j)\right|^2\le D_*.
$$

第一式用 $\sum_{k\le U} k(X/k)=XU$，第二式用 $k(X/k)^2\le X^2/Y$。

对 $T_N$ 的两组互异限制分别作有限容斥。无等式限制的一项为 $V_N^4$。如果至少有一个 $m$ 被要求重复，按要求相同的 $m$ 分块，设其中有 $s$ 个单点块。先把单点块求和得到向量 $\sum_m v_m$。其余块暂固定各自的 $m$。若若干 $k_i$ 被要求相等，固定 $j_i$ 后对该共同 $k$ 的绝对值求和，按 Hölder 不等式和 $\ell^p$ 范数随 $p\ge2$ 单调不增，上界为该组中各向量二范数的乘积。再对重复块使用

$$
\sum_m\|v_m\|_2^b\le D_*^{b/2}\qquad(b\ge2).
$$

因此每个这类容斥项 $\ll V_N^{s/2}D_*^{4-s/2}$，且 $s\le6$。若 $m$ 未被要求重复而有 $k_i$ 被要求相等，先独立做全部 $m$ 和 $j$ 的求和。设剩余 $k$ 块数为 $b\le3$，对应项 $\ll V_N^bD_*^{4-b}$。所有容斥系数均为绝对常数。用 Young 不等式把这些误差之和吸收，得到

$$
|T_N-V_N^4|\le\tfrac12 V_N^4+C D_*^4.
$$

故 (H') 导出 $\sum V_N^4\ll X^{8-\eta}+X^{23/3+o(1)}$，足以证明 (H) 中某个正的节省。反向也能由 (H) 推出某个正节省的 (H')。这一步是精确定位未证项，并没有把本质难度降低成已知结论。

## 假设的含义和剩余缺口

这些条件只涉及一个素数端和另一端的真合数。对固定 $N$，即便删去每一对真配对中较大的素数，$V_N$ 与 $T_N$ 仍保持原值。要注意这个不变性仅针对该中心，其他中心可以变化。若将同一改动用于 (2) 左边的 $\Lambda_{>Y}$，则右边由未改动的 $\log$、$\mu$ 和不超过 $Y$ 的素数幂决定，在被删的素数上仍给出 $\log p$，等式失效。对只改动合数的影子，若改的是卷积一端，失效位置仍是 $\mu*a_1=\Lambda_{>Y}$。若改的是另一端，必须另外验证进程估计、主项和方差假设是否仍成立。

因此高阶条件没有将配对计数写进被估计的量。它仍可能比存在性更难证明。既然与 GRH 合用能推出接近渐近式的结论，就不能称它在形式逻辑上严格弱于哥德巴赫猜想。

平均估计没有排除单点峰值。把 (3) 的逐模数根号误差直接加到 $k\asymp K$ 的方差中，对普通进程给出的上界量级为 $X K^2 X^{o(1)}$，在 $K>\sqrt X$ 时已超过所需尺度。对固定步长 $k$ 的进程，沿 $N\mapsto N+tk$ 传播最多得到约 $X/k$ 个同余中心，且 $a_1(m)$ 不平移不变。不同 $k$ 的这些中心也不一致。上述证明没有从这些操作得到 (H')，也没有取得无条件逐点下界。

## 三阶方案

本节另取 $A=1000$，

$$
Y=\lfloor X^{1/3}L^A\rfloor,\quad U=\lfloor X/Y\rfloor,\quad
Z=X^{1/3}L^{-4A},\quad W=L^{4A},\quad Q=\lfloor X^{4/9}\rfloor.
$$

以下估计只要求 $X$ 充分大。$A$ 的选取留了大量余量。记 $\mathcal P$ 为 $[W,Z]$ 内的素数，$\nu(b)$ 为 $b$ 的不同素因子中属于 $\mathcal P$ 的个数。取覆盖 $[1,X]$ 的最小二次幂长度整数区间 $[1,2^h]$，反复平分至单点，记所得全部区间为 $\mathcal I$。任意一个整数子区间都能拆成 $O(L)$ 个互不交叠的这种区间。

保留 $a_0,a_1$，其中 $a_1$ 用本节的新 $Y$，并对每个 $I\in\mathcal I$ 加入两个权

$$
u_I(b)=\sum_{\substack{p\mid b\\p\in\mathcal P\cap I}}1,\qquad
w_I(b)=\sum_{\substack{e\mid b\\2\le e\le Y,\ e\in I}}
\frac{\Lambda(e)}{1+\nu(b/e)}.
$$

把全部权记作 $a_j$。它们在 1 处都为零，且

$$
\sum_j |a_j(b)|^2\ll L^3 \quad(1\le b\le X).
$$

这是因为每层二进区间互不交叠，该层的非负权总和 $\ll L$。以新范围和全部权定义

$$
\mathcal V_N=\sum_{Y<k\le U} k\sum_j
\left|\sum_{b\le X/k}a_j(b)R(N-kb)\right|^2.
$$

以下证明

$$
\begin{aligned}
\sum_{N\in I_X}\mathcal V_N &\ll X^{8/3} L^{-A+10},\\
\left|\sum_{p+p'=N}\log p\log p'-N\mathfrak S(N)\right|
&\ll X L^{-1/2}+L^{5/2}\sqrt{\mathcal V_N}.
\end{aligned}\tag{7}
$$

所以只需附加全平均条件

$$
\sum_{N\in I_X}\mathcal V_N^3\ll X^6 L^{-30}.\tag{H3}
$$

例如，若三阶矩满足

$$
\sum_{N\in I_X}\mathcal V_N^3
\ll X L^{100}\left(X^{-1}\sum_{N\in I_X}\mathcal V_N\right)^3,
$$

则由 (7) 可推出 (H3)。这三阶条件与前述四阶条件的取样权不同，未证明哪一个条件在逻辑上更弱。

### 三阶方案的平均估计

展开全部权的平方再用 $\sum_j|a_j(m)a_j(m')|\ll L^3$，前文的 (4)、(5) 只需把对数损失各添一次。还需要

$$
\int_0^1|\widehat R|^2\ll X L^2.
$$

对 $B_Q$，不同频率间距至少 $Q^{-2}$，故几何和和 $2|ab|\le |a|^2+|b|^2$ 给出二次和上界

$$
(X+O(Q^2L))\sum_{q\le Q}\frac{1}{\varphi(q)}\ll XL.
$$

最后一步用 $n/\varphi(n)=\sum_{d\mid n}\mu(d)^2/\varphi(d)$，且 $\sum_d1/(d\varphi(d))<\infty$。真实 $\Lambda$ 的二次和平凡地 $\le XL^2$。于是小弧贡献 $\ll X^3L^7/Y$。

主弧上用下面的 GRH 推论，统一于 $\chi\bmod q,\ q\le X,\ |\beta|\le 1/2$，

$$
\left|\sum_{n\le X}\Lambda(n)\chi(n)e(\beta n)
-1_{\chi=\chi_0}\sum_{n\le X}e(\beta n)\right|
\ll \sqrt{X(1+X|\beta|)}\,L^{O(1)}.\tag{8}
$$

这里给出推导。令 $F(s)=(s-1)^{1_{\chi=\chi_0}}L(s,\chi)$，由 GRH 它在 $\Re s>1/2$ 无零。对中心 $2+it$、半径 $3/2-1/(2L)$ 的圆盘有 $\log|F|\le C_0(L+\log(2+|t|))$。非主特征用周期部分和界和分部求和即可，主特征用去极点后的 $\zeta$ 的积分表达式及有限 Euler 因子。在圆心由绝对收敛 Euler 积有 $\log|F|\ge-C_0$。对足够大的常数 $C$，用正调和函数 $C(L+\log(2+|t|))-\log|F|$ 的圆盘 Harnack 不等式和内点梯度估计可得

$$
|F'/F(\sigma+it)|\ll L^2(L+\log(2+|t|)),\qquad
1/2+1/L\le\sigma\le2.
$$

取光滑函数 $w$，在 $[1,X]$ 为一，在 $[1/2,X+1/2]$ 外为零，两端过渡的一切固定阶导数有常数上界。对 $f(x)=w(x)e(\beta x)$ 作 Mellin 反演，将 $-L'/L$ 的积分线移到 $\sigma=1/2+1/L$。主特征留数 $\int f(x)\,dx$ 与所需离散和相差 $O(1+X|\beta|)$。令 $T=20(1+X|\beta|)$，Mellin 变换 $\widetilde f(s)=\int_0^\infty f(x)x^{s-1}\,dx$ 在 $|t|\le T$ 的一范数由 Plancherel 及柯西不等式为 $O(X^\sigma\sqrt T)$。当 $T<|t|\le X^{10}$，对相位 $t\log x+2\pi\beta x$ 分部一次，因 $|t+2\pi\beta x|\gg|t|$ 得 $O(X^\sigma/|t|)$ 的逐点界。当 $|t|>X^{10}$，按 $x^{it}$ 分部两次得 $O(X^{\sigma+2}/t^2)$。这些界同时保证移线的水平边消失并推出 (8)。

在固定的 $q$ 上，前文的乘法特征展开系数对 $a$ 的依赖为乘上 $\chi(a)$ 或其共轭。因此对 $a$ 作既约类正交，结合 (8)、系数平方和为一以及前文 $O(QX^{o(1)})$ 的其余频率估计，可得

$$
\sum_{a\bmod q}^*|\widehat R(a/q+\beta)|^2
\ll\varphi(q)X(1+X|\beta|)L^{O(1)}.
$$

与增强版 (5) 相乘，主弧总和

$$
\ll X^3 L^{O(1)}\sum_{q\le Y}\frac{\varphi(q)}q\frac1{qP}
\ll X^2Y L^{O(1)}=o(X^{8/3}L^{-A}).
$$

这就证明了 (7) 的第一式。

### 超过 $U$ 的乘积如何移回方差

前文 (2) 的展开仍然成立。$k>Y$、$k\le Y$ 的对数项、$ke\le Q$ 及 $Q<ke\le U$ 的估计照用。现在多出

$$
-\sum_{\substack{k,e\le Y\\ke>U}}\mu(k)\Lambda(e)
\sum_{m\le X/(ke)}R(N-kem).\tag{9}
$$

此时 $k,e>U/Y>Z$，$m\le Y$。下文先忽略有 $p\in\mathcal P$ 满足 $p^2\mid k$ 或 $p^2\mid m$ 的项。最后会对原和及重组后的这些误差统一估计。

若 $\nu(k)>0$，用

$$
\mu(k)=-\sum_{p\in\mathcal P,\ p\mid k}
\frac{\mu(k/p)}{1+\nu(k/p)}.
$$

记 $k=pr$，令 $t=re,\ b=pm$，则 $Y<t\le U$，因为 $U/Z>Y$ 且 $Y^2/W<U$。固定 $r,e$，只需 $U/t<p\le Y/r$，这可用 $O(L)$ 个二进区间分解。内和即 $u_I$ 的和。固定 $t$ 后，每个 $re=t$ 的系数绝对值至多 $\Lambda(e)$，所有区间合计的系数一范数 $\ll L^2$。

若 $\nu(k)=0$ 且 $\nu(m)>0$，在 $m=pr$ 上用

$$
1=\sum_{p\in\mathcal P,\ p\mid m}\frac1{1+\nu(m/p)}.
$$

令 $t=kp,\ b=er$。由于 $(U/Y)W>Y$ 且 $YZ<U$，仍有 $Y<t\le U$。对固定 $k,p$，将 $U/k<e\le Y$ 拆成 $O(L)$ 个区间，内和即 $w_I$ 的和。固定 $t$ 时，$p\mid t$ 的选择至多 $O(L)$ 个，所有系数一范数仍 $\ll L^2$。两种重组的总和均由柯西不等式控制在 $O(L^{5/2}\sqrt{\mathcal V_N})$ 内。

为核算例外项，对任意集合 $S\subset[1,X]$，所有产品 $n=kem\in S$ 的项，即使额外乘上 $O(L)$ 的重复计数因子，绝对值总和也至多

$$
\ll L^2\sum_{\substack{n\in S\\n<N}}\tau(n)^2|R(N-n)|
\ll L^{90}\sqrt{X|S|}.\tag{10}
$$

这里 $\tau_3(n)\le\tau(n)^2$。由 $\varphi(dr)\ge\varphi(d)\varphi(r)$ 和 $\sum_{r\le X}1/\varphi(r)\ll L$，有 $|B_Q(n)|\ll L^3\tau(n)$（$1\le n\le X$）。两次柯西不等式给出的因子是

$$
L^2 |S|^{1/2}\left(\sum_{n\le X}\tau(n)^8\sum_{m\le X}|R(m)|^4\right)^{1/4}
\ll L^{2+(255+27)/4}\sqrt{X|S|}.
$$

所用的 $\sum_{n\le X}\tau(n)^j\ll_j XL^{2^j-1}$ 由 $\tau(n)^j\le\tau_{2^j}(n)$ 及调和级数得到，逐素数幂的不等式可把 $j$ 个介于零和指数之间的数，按每一层哪些数达到该层来编码。

含前述平方因子的 $S$ 大小至多 $O(X/W)$。原和中 $m\le Z$ 的产品个数至多 $Y^2Z\le XL^{-2A}$。当 $e$ 是指数至少为二的素数幂时，产品个数至多 $O(Y^{5/2}L)$。若 $k$ 或 $m$ 大于 $Z$、无中等素因子、且没有大于 $Z$ 的素因子，它是 $W$ 光滑数。取 $\delta=1/(8A)$，这样的数在 $[1,Y]$ 内的个数至多

$$
Y^{1-\delta}\prod_{p\le W}(1-p^{-1+\delta})^{-1}
\le Y^{1-\delta}\exp(O_A(\sqrt L)).
$$

乘上 $Y^2$ 仍有幂节省。这些情形由 (10) 都给出 $o(XL^{-1})$。对于重组的两个和，只需把被临时忽略的平方因子项补入完整范围，再按 (10) 扣除误差。

余下的 $k=up,\ e=q,\ m=vr$，其中 $p,q,r>Z$ 都是素数，$u,v\le Y/Z$。若 $p$ 或 $q$ 整除 $N$，各有 $O(1)$ 个选择，产品个数至多 $X^{2/3}L^{O_A(1)}$，仍用 (10)。此后 $(pq,N)=1$。

### 三个大素数的剩余项

固定 $u,v,p,q$，令 $a=uvpq$，$H=\min(Y/v,X/a)$。只需研究 $H>Z$ 的情形。以下证明对任意固定 $\epsilon>0$，

$$
\sum_{\substack{Z<r\le H,\ r\ {\rm prime}\\N-ar>0}} |R(N-ar)|
\ll_{\epsilon,A} H L^{\epsilon}.\tag{11}
$$

由于 $\sum_{Z<p\le Y}1/p\ll_A(\log L)/L$（素数计数初等上界及分部求和），把 (11) 与 $H\le X/(uvpq)$、$\Lambda(q)\le L$ 合并，(9) 中三个大素数的余量至多

$$
\ll_{\epsilon,A} X L^{1+\epsilon}
\left(\sum_{u\le Y/Z}1/u\right)^2
\left(\sum_{Z<p\le Y}1/p\right)^2
\ll_{\epsilon,A} X L^{-1+\epsilon}(\log L)^4.
$$

取 $\epsilon=1/4$ 已足以推出 (7) 的第二式。

先给出对 $B_Q$ 的一个点态估计。对 $2\le n\le X$，记 $P^-(n)$ 为最小素因子，有

$$
|B_Q(n)|\ll \tau(n)\big(\log P^-(n)+(\log L)^C\big).\tag{12}
$$

事实上，由除数展开，

$$
B_Q(n)=\sum_{\substack{d\mid n\\d\le Q}}\frac{d\mu(d)}{\varphi(d)}
\sum_{\substack{s\le Q/d\\(s,d)=1}}\frac{\mu(s)^2}{\varphi(s)}.
$$

内和在上限 $T\ge1$ 时等于 $\varphi(d)\log T/d+O((\log L)^C)$。为验证这一点，把内层函数写成 $(1/n)*f_d$，其中 $(1/n)$ 表示取值 $n^{-1}$ 的算术函数，$f_d$ 是积性函数。$p\nmid d$ 时 $f_d(p)=-f_d(p^2)=1/(p(p-1))$，$p\mid d$ 时 $f_d(p)=-1/p$，其余正次素数幂取零。将调和级数替换成对数时，连同截断尾部的误差均由 $\sum_b |f_d(b)|(1+\log b)$ 控制。这里 $\sum f_d=\varphi(d)/d$，且

$$
\sum_b |f_d(b)|(1+\log b)
\ll \prod_{p\mid d}(1+1/p)\left(1+\sum_{p\mid d}\frac{\log p}{p}\right)
\ll (\log L)^C.
$$

末式可将素因子在 $L^2$ 处分开，较小者用素数计数初等上界，较大者用 $\sum_{p\mid d}\log p\le L$。同样有 $d/\varphi(d)\ll(\log L)^C$。于是 $B_Q(n)$ 与 $\sum_{d\mid n}\mu(d)\max(\log(Q/d),0)$ 相差至多 $O(\tau(n)(\log L)^C)$。对最后的和，把无最小素因子 $p=P^-(n)$ 的平方自由 $d$ 和 $pd$ 配对，每对的贡献不超过 $\log p$，从而得到 (12)。

在 (11) 中 $\Lambda$ 端由 $\Lambda\le L$ 及素数个数 $O(H/L)$ 处理。$N-ar=1$ 至多出现一次，$B_Q(1)\ll L$。令 $g=(a,N)\le uv\le L^{10A}$，$n_r=(N-ar)/g=b-cr$，于是 $(b,c)=1$ 且 $\tau(g)\le L^{o(1)}$。若 $g>1$，则 $\log P^-(N-ar)\le\log g=O_A(\log L)$。若 $g=1$，则可以按 $n_r$ 的最小素因子分组。

下面处理 $n_r>0$ 的除数函数。取 $\gamma=1/20$，$\lambda=c_1\log L$，$z=X^{1/\lambda}$，其中固定 $c_1>0$ 足够小，使 $2^\lambda\le L^{\epsilon/4}$。称 $n_r$ 的所有不超过 $z$ 的素因子连同重数之积为 $s_r$。若 $s_r\le X^\gamma$，则

$$
\tau(n_r)\le 2^\lambda\sum_{\substack{d\mid n_r\\d\le X^\gamma}}1,
$$

因为大于 $z$ 的素因子个数计重数至多 $\lambda$。

若 $s_r>X^\gamma$，取一个素因子都不超过 $z$ 的除数 $X^\gamma<d\le X^\gamma z$。每个这样的 $d$ 至多给出 $O(H/d)$ 个整数 $r$，因为 $(b,c)=1$，有解即 $(c,d)=1$。取 $\sigma=(\log\lambda)/(2\log z)$，则这些 $r$ 的个数对每个固定 $B>0$ 都是

$$
\ll H X^{-\gamma\sigma}\prod_{p\le z}(1-p^{-1+\sigma})^{-1}
\ll_B H L^{-B}.
$$

乘积的对数 $\ll\log L+\sqrt\lambda\log\lambda$，由 $p^\sigma-1\le \sigma e^{\sigma\log z}\log p$ 和素数计数初等上界得出，负指数为 $-\gamma\lambda\log\lambda/2$。为处理这些例外的权，注意 $\sum_{r\le H,\ n_r>0}\tau(n_r)^2\ll H L^{C_\gamma}$。确实，可先取出大于 $X^{\gamma/2}$ 的至多 $2/\gamma$ 个素因子，把其余素因子依次乘入当前块，乘积将超过 $X^\gamma$ 时另开一块。除最后一块外，各块都大于 $X^{\gamma/2}$，块数至多 $2/\gamma+1=41$。取各块除数个数的最大值，得到

$$
\tau(n_r)^2\le 2^{80}\sum_{\substack{d\mid n_r\\d\le X^\gamma}}\tau(d)^{82}.
$$

逐 $d$ 计数，用 $\sum_{d\le X^\gamma}\tau(d)^{82}/d\ll L^{2^{82}}$ 即可。故例外项用柯西不等式可节省任意对数幂。

最后，对 $d\le X^\gamma$，满足 $d\mid n_r$ 的素数 $Z<r\le H$ 至多 $O(H/(\varphi(d)L))$。若剩余类非既约，因 $r>Z>d$ 没有贡献。既约类情形的上筛推导见下段。若再限 $P^-(n_r)>s$，则只需允许素因子全大于 $s$ 的 $d$，包括 $d=1$，且

$$
\sum_{\substack{d\le X^\gamma\\p\mid d\Rightarrow p>s}}\frac{1}{\varphi(d)}
\ll \frac{L}{\log(2s)}\qquad(1\le s\le X).
$$

当 $s\le X^\gamma$ 时，对相应 Euler 积使用 $\prod_{p\le t}(1-1/p)^{-1}\asymp\log(2t)$ 即可。该乘积下界由调和级数得到，上界将 $1/p$ 替换成 $1/p^{1+1/\log t}$，乘积比值由 $\sum_{p\le t}\log p/p=O(\log t)$ 控制。当 $s>X^\gamma$ 时只剩 $d=1$。因此在 $s_r\le X^\gamma$、$n_r>1$ 时，

$$
\sum_{\substack{Z<r\le H,\ r\ {\rm prime}\\s_r\le X^\gamma,\ n_r>1\\P^-(n_r)>s}}\tau(n_r)
\ll \frac{2^\lambda H}{\log(2s)}.
$$

若 $g=1$，按 $\log P^-(n_r)$ 分成 $O(\log L)$ 个倍增区间，每一段使用对应的下端点 $\log s$，最小的常数段直接用 $s=1$。这就抵消 (12) 的最小素因子对数。若 $g>1$，用 $s=1$、$\tau(gn_r)\le\tau(g)\tau(n_r)$ 及 $\log P^-(gn_r)\le\log g$。$n_r=1$ 最多出现一次。最后由 $2^\lambda\le L^{\epsilon/4}$ 推出 (11)。

为完整起见，上筛取 $J=X^{1/40}$，记 $\mathcal D$ 为不超过 $J$ 且与 $d$ 互素的平方自由数，$G=\sum_{h\in\mathcal D}1/\varphi(h)$。取 $y_h=\mu(h)/(\varphi(h)G)$，$\xi_\ell=\ell\sum_{\ell s\in\mathcal D}\mu(s)y_{\ell s}$。有限反演给出 $\xi_1=1$、$|\xi_\ell|\le\ell/\varphi(\ell)$ 和 $\sum_{h\mid \ell,\ell\in\mathcal D}\xi_\ell/\ell=y_h$。对进程内所有正整数 $r\le H$ 求和 $(\sum_{\ell\mid r,\ell\in\mathcal D}\xi_\ell)^2$，所有目标素数均贡献一。由 $(u,v)=\sum_{h\mid u,v}\varphi(h)$，主项为 $(H/d)\sum_h\varphi(h)y_h^2=H/(dG)$，余项 $O(J^2L^{O(1)})$。按整数的不同素因子之积分组合并调和级数，可得 $\log J\ll\sum_{h\le J}\mu(h)^2/\varphi(h)\le Gd/\varphi(d)$。这证明所用上界。

### 三阶只保留互异内指标

三阶情形仍可作部分去重。令 $\widetilde T_N$ 为 $\mathcal V_N^3$ 按三对向量内积展开后，六个内指标 $b_1,\ldots,b_6$ 两两不同的项之和。此处不限制三个外指标是否相等。把 $(k,j)$ 看成一个向量坐标，前文 $m$ 重复块的容斥证明照用。所需的对角上界是

$$
\sum_b\|v_b\|^2\ll U L^3 \sum_{n<N}\tau(n)|R(N-n)|^2
\ll X^{5/3}L^{-A+30},
$$

最后用 (10) 中的固定次除数矩估计。故

$$
\left|\widetilde T_N-\mathcal V_N^3\right|
\le\tfrac12\mathcal V_N^3+O(X^5L^{-3A+90}).
$$

只假设 $\sum_{N\in I_X}\widetilde T_N\le C X^6L^{-30}$ 的单侧上界，也足以导出 (H3)。这里没有为该带符号六项相关的总和取得所需上界。三阶方案的严格内容是重新分组、均值估计及上述条件蕴含关系。

## 四阶权的小规模核算

按前半篇的 $Y=\lfloor X^{1/3}\rfloor$、$Q=\lfloor X^{4/9}\rfloor$，对 $I_X$ 内每个偶数进行双精度计算。直接求和使用 Python 标准库，全程没有用 FFT。用整数比较校正根号取整。先筛出 $\mu,\varphi,\Lambda$，把 $B_Q$ 中每个除数 $d$ 对应的系数 $d\sum_{d\mid q,\ q\le Q}\mu(q)\mu(q/d)/\varphi(q)$ 加到 $d$ 的全部正倍数上。另对 $Y<d\le U$ 的每个 $d$，把 $\Lambda(d)$ 加到 $a_1(d),a_1(2d),\ldots$。对每个 $N=X/2+2,X/2+4,\ldots,X$ 与 $Y<k\le\min(U,\lfloor(N-1)/2\rfloor)$，直接枚举 $2\le m\le\lfloor(N-1)/k\rfloor$。分别累加 $R(N-km)$ 和 $a_1(m)R(N-km)$，将两个累加值的平方之和乘以 $k$，再对 $k$ 求和。表中 $\bar V$ 按 $|I_X|$ 归一化，$M_4=|I_X|^{-1}\sum_{N\in I_X}(V_N/\bar V)^4$。

| $X$ | $Y$ | $Q$ | 偶数中心数 | 峰值所在 $N$ | $\max V_N/\bar V$ | $M_4$ |
|---:|---:|---:|---:|---:|---:|---:|
| 512 | 8 | 16 | 128 | 506 | 3.57980 | 6.70862 |
| 1024 | 10 | 21 | 256 | 990 | 4.90306 | 8.22628 |
| 2048 | 12 | 29 | 512 | 2040 | 4.16600 | 5.54451 |
| 4096 | 16 | 40 | 1024 | 3990 | 4.12030 | 4.28298 |
| 8192 | 20 | 54 | 2048 | 8190 | 3.96466 | 4.13287 |

该实验没有验证任何渐近假设。三阶权依赖极大的对数幂，在这些规模下不具备所需的区间关系，没有据此估算三阶条件。

本稿只使用任务给定的 GRH 输入及文内推导，未打开或引用外部资料。

## 附录　将三阶方案的均值增益提高到超过任意固定对数幂

本附录保留三阶方案的全部权及其定义方式，改用

$$
B=L^{1/16},\qquad
Y=\lfloor X^{1/3}e^B\rfloor,\qquad U=\lfloor X/Y\rfloor,\qquad
Z=X^{1/3}e^{-4B},\qquad W=e^{4B},\qquad Q=\lfloor X^{4/9}\rfloor.
$$

这里的 $B$ 是一个实参数，与前面的三角和 $B(\alpha)$ 及 $B_Q(n)$ 区分。记按上述参数构成的方差为 $\mathcal V_N$。可将 (7) 改为

$$
\begin{aligned}
\sum_{N\in I_X}\mathcal V_N &\ll X^{8/3}e^{-B}L^{10},\\
\left|\sum_{p+p'=N}\log p\log p'-N\mathfrak S(N)\right|
&\ll XL^{-1/2}+L^{5/2}\sqrt{\mathcal V_N}.
\end{aligned}\tag{13}
$$

### 参数和平均估计

有 $U=X^{2/3}e^{-B}(1+o(1))$，$U/Y=X^{1/3}e^{-2B}(1+o(1))>Z$。还满足

$$
Y<Q<U<Y^2,\qquad U/Z>Y,\quad Y^2/W<U,\quad (U/Y)W>Y,\quad YZ<U.
$$

这些不等式中需要吸收取整的各个比值均趋于无穷。故 (9) 的两次重新分组仍精确适用。特别地，$ke>U$ 意味着 $ke\ge U+1>X/Y$，所以 $kem\le X$ 自动给出 $m<Y$。所有权的平方和上界仍为 $O(L^3)$，每个二进区间分解仍只需 $O(L)$ 项。

取 $P=\lceil10X/Y\rceil$，则 $Q/P=o(1)$，前文主弧估计给出的 $X^2Y L^{O(1)}=X^{7/3+o(1)}$ 小于 (13) 第一式的上界。小弧估计给出 $X^3L^7/Y\ll X^{8/3}e^{-B}L^7$。这证明了第一式。逐点展开中，除 (9) 的剩余贡献外，原误差为

$$
O\left((\sqrt X Q+NQ^{-1/2}+Y^2)X^{o(1)}
+L^{5/2}\sqrt{\mathcal V_N}\right).
$$

前三项均有固定幂次节省。

### 例外项

(10) 的证明只用固定次除数矩，故不受本附录的参数变化影响。含所排平方因子的产品个数为 $O(Xe^{-4B})$，$m\le Z$ 的产品个数至多 $Y^2Z\le Xe^{-2B}$，$e$ 为高次素数幂时至多 $O(Y^{5/2}L)=X^{5/6+o(1)}$。经 (10) 这三种情形都给出 $o(X/L)$。

对 $W$ 光滑数取 $\delta=1/(8B)$，因 $p^\delta\le e^{1/2}$ 对 $p\le W$ 成立，故

$$
\prod_{p\le W}(1-p^{-1+\delta})^{-1}\le L^{O(1)}.
$$

这里有限个小素数的因子有界，其余因子的对数和由 $\sum_{p\le W}1/p\ll\log\log W$ 控制。Rankin 上界给出此类整数在 $[1,Y]$ 内的个数至多

$$
Y^{1-\delta}L^{O(1)}\le Y e^{-cL/B}L^{O(1)}
$$

其中 $c>0$ 为绝对常数。乘上 $Y^2$ 后，因 $L/B$ 比 $B$ 大一个无界因子，仍为 $o(XL^{-D_0})$，对每个固定的 $D_0>0$ 都成立。所以 (10) 仍能处理全部此类例外。余下 $k=up,\ e=q,\ m=vr$，其中 $p,q,r>Z$ 为素数，$u,v\le Y/Z\le e^{5B}$。若 $p$ 或 $q$ 整除 $N$，因该素数大于 $X^{1/3-o(1)}$，它只有 $O(1)$ 个选择，其余变量给出 $X^{2/3+o(1)}$ 个产品上界，仍由 (10) 处理。

### 对公因子取平均

现在 $(pq,N)=1$。沿用 (11) 的 $a=uvpq$、$H=\min(Y/v,X/a)>Z$ 和 $g=(a,N)=(uv,N)$。这次 $g\le e^{10B}$，不能直接沿用固定对数幂大小的估计。对任意固定 $\epsilon>0$，我们使用

$$
\sum_{\substack{Z<r\le H,\ r\ {\rm prime}\\N-ar>0}}|R(N-ar)|
\ll_\epsilon H L^\epsilon\,\tau(g)(1+\log g).
\tag{14}
$$

为核实统一性，先以素数计数及 $\Lambda\le L$ 控制 $\Lambda$ 部分，因为 $\log H\asymp L$。写 $N-ar=g n_r$，其中 $n_r=b-cr$，$(b,c)=1$。在 (11) 的证明中，$g=1$ 的情形完全不变。$g>1$ 时对 $n_r>1$ 用 (12) 及

$$
\tau(gn_r)\le\tau(g)\tau(n_r),\qquad \log P^-(gn_r)\le\log g.
$$

该证明对 $n_r$ 的除数函数使用 $s=1$ 的上筛。相应的光滑例外估计仍然一致，因为 $\gamma=1/20$，$\lambda=c_1\log L$，故 $X^{\gamma+1/\lambda}<Z<H$ 最终成立。每个所用除数 $d$ 的进程计数仍为 $O(H/d)$。例外的除数矩处理作用在 $n_r$ 上，外部因子 $\tau(g)(1+\log g)$ 无需吸收。正常项合计为 $O(2^\lambda H)$，取 $c_1$ 使 $2^\lambda\le L^{\epsilon/4}$，即可吸收 (12) 的固定次 $\log L$。$n_r=1$ 至多一次，单项由 $|B_Q(n)|\ll L^3\tau(n)$ 控制。于是得到 (14)。

令 $T=e^{5B}$。由 $g\mid (u,N)(v,N)$、除数函数的次乘性和 $\log g\le10B$，

$$
\begin{aligned}
\sum_{u,v\le T}\frac{\tau((uv,N))(1+\log (uv,N))}{uv}
&\ll B\left(\sum_{u\le T}\frac{\tau((u,N))}{u}\right)^2,\\
\sum_{u\le T}\frac{\tau((u,N))}{u}
&=\sum_{\substack{d\mid N\\d\le T}}\frac1d\sum_{j\le T/d}\frac1j
\le (1+5B)\prod_{\ell\mid N,\ \ell\ {\rm prime}}(1-1/\ell)^{-1}
\ll B(\log L)^C .
\end{aligned}
$$

末式与 (12) 的证明相同，将素数在 $L^2$ 处分开即可。又由素数计数上界及分部求和，

$$
\sum_{Z<p\le Y}\frac1p\ll \frac{1+\log(Y/Z)}{L}\ll B/L.
$$

据 (14)、$H\le X/(uvpq)$ 和 $\Lambda(q)\le L$，三个大素数的项合计至多

$$
\ll_\epsilon X L^{1+\epsilon} B^3(\log L)^{O(1)}
\left(\frac B L\right)^2
=X L^{-1+\epsilon}B^5(\log L)^{O(1)}.
$$

取 $\epsilon=1/8$ 时，对数幂指数为 $-1+1/8+5/16=-9/16$，所以这部分是 $o(X L^{-1/2})$。至此 (13) 的第二式得证。

### 所需的三阶集中程度

上述增益允许归一化三阶矩超过任意固定对数幂。例如，若额外假设

$$
\sum_{N\in I_X}\mathcal V_N^3
\ll X e^{2B}\left(X^{-1}\sum_{N\in I_X}\mathcal V_N\right)^3,
$$

则由 (13) 得右侧 $\ll X^6e^{-B}L^{30}=o(X^6L^{-30})$，足以推出 (H3)。对六个互异内指标的版本，仅须把原先对角上界中的 $X^{5/3}L^{-A+30}$ 替换为 $X^{5/3}e^{-B}L^{30}$，其三次方在 $O(X)$ 个中心求和后仍为 $o(X^6L^{-30})$。这些是均值和条件蕴含关系的加强，三阶集中假设本身尚未证明。
