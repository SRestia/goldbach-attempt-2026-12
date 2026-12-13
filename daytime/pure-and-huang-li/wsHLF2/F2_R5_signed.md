# F2 第五轮附稿　先合并奇偶层，精确留下素数对误差

沿用 [主稿](F2_R5.md) 的 $N,L,M,\beta$ 和 $O_*$。以下取单端点。$q$ 的平方自由 Möbius 相位已经吸收在外侧，内权是 $\mu(k)1_{\mu^2(qk)=1}$。将 $(qk,N)=1$ 加入的原始总误差是 $N^{o(1)}$。设
\[
 e^{M^4}\le Z\le e^{L/M^6},\qquad
 a=q_{\le Z},\quad b=k_{\le Z},\qquad
 \delta=M^{-2},\qquad X=N^\beta.
\]
下标表示所有 $\le Z$ 的素因子部分。$f(a,b)$ 为**任意**模长至多 1 的函数，可以依赖 $N$。记
\[
 \begin{split}
 S_i(f;X)&=\sum_{\substack{1\le q\le X,\ qk<N\\(qk,N)=1}}
 (\log q)^i\mu^2(qk)\mu(k)\Lambda(N-qk)f(a,b),\quad i=0,1,\\
 \mathfrak S(v)&=\prod_{p\mid v}(1-1/p)^{-1}
    \prod_{p\nmid v}\left(1-\frac1{(p-1)^2}\right),\\
 D_s&=\sum_{\substack{P>Z,\ sP<N\\P\ \mathrm{prime},\ P\nmid N}}
 (\log P)\Lambda(N-sP)-\frac{N}{s}\mathfrak S(Ns).
 \end{split}
 \tag{S5.1}
\]
$i=0$ 时 $q=1$ 的权取 1。以下 $s,a,b$ 的小素数和均取平方自由、与 $N$ 互素、$P^+\le Z$，且 $ab=s$ 时 $a,b$ 互素。空积 1 允许。$D_s$ 中的减项是下文从 GRH 主项推出来的，无须假设素数对猜想。

## 1　一个带符号的恒等渐近式

对每个充分大的偶数、全部上述 $f,Z$ 一致，
\[
 \boxed{\displaystyle
 S_0(f;X)=O_*(N),\qquad
 S_1(f;X)=\sum_s D_s\sum_{ab=s}\mu(b) f(a,b)+O_*(N).
 }\tag{S5.2}
\]
$\sum_s$ 可限于 $s\le N^{\delta/10}$，或不设上限。更一般地 $N^{1/2+\delta}\le X\le N^{1-\delta}$ 时成立。特别对任意这一区间内的**子区间**，$i=0,1$ 两个和均为 $O_*(N)$。这一步有任意小素因子标签的总变差精度，但不允许任意逐 $q$ 相位。$S_0$ 去掉 $q=1$ 时必须扣除该行，不能将其忽略。

### 1.1　补齐全部除数

固定 $m=qk$ 平方自由、$(m,N)=1$，写 $m=su$，$s=m_{\le Z}$。在 $ab=s$ 固定后，分配 $u$ 的全部素因子，两个和的内系数分别为
\[
 \mu(b)f(a,b)1_{u=1},\qquad
 \mu(b)f(a,b)\big((\log a)1_{u=1}+\Lambda(u)\big).
 \tag{S5.3}
\]
这是 $\mu*1=1_{\{1\}}$、$\mu*\log=\Lambda$。$u$ 平方自由，故第二项只剩 $u=P>Z$ 为素数。只含小素数的 $m$ 对任一原和均为 $O_*(N)$，同样可删去 $s>N^{\delta/10}$。事实上对所有平方自由 $m$，$s\mid m$，可先在 $s$ 上用主稿 (V14) 再用除数矩及 Cauchy；$m\le N^{\delta/10}$ 可直接计。$\mathfrak S(Ns)$ 在这里的光滑范围内至多 $L^{O(1)}$，因素数并集上的乘积 $\prod_{p\le Z}(1-1/p)^{-1}\ll\log Z$，大于 $Z$ 且整除 $N$ 的修正可忽略。故右端相同截断合法。

### 1.2　$q>X$ 的真实主项

先固定 $k<N/X$。要求它平方自由且 $(k,N)=1$。对 $q>X$ 的和用主稿 §4.2 第一重 GRH 展开，这时短变量是 $k$，不对 $k$ 作无符号平均。$p>Z$ 的平方和互素条件先按 $m$ 去掉，随后局部主项中的 $k/\varphi(k)$ 仅保留 $p\le Z$ 的部分，误差 $O_*(N)$。若 $p\mid N$，长变量 $q$ 在素数主项上一律为单位。若 $p\le Z,\ p\nmid N$，则

* $p\mid b$ 时，$q$ 必须为单位，保留比例 $1-1/p$ 与 $k/\varphi(k)$ 的因子相消。
* $p\mid a$ 时，$q$ 恰好被 $p$ 整除一次，概率 $1/\varphi(p)-1/\varphi(p^2)=1/p$。
* $p\nmid ab$ 时，$q$ 是单位，概率 $1-1/(p-1)$。

于是定义
\[
 C_Z(s)=\prod_{\substack{p\le Z\\p\nmid Ns}}\frac{p-2}{p-1},\qquad
 I_i(k)=\int_X^{N/k}(\log v)^i\,dv,\quad k<N/X .
\]
长变量主项合计为
\[
 \sum_{s}\sum_{ab=s}
 \frac{\mu(b)f(a,b)}a C_Z(s)
 \sum_{\substack{w<N/(Xb)\\ P^-(w)>Z}}\mu(w) I_i(bw).
 \tag{S5.4}
\]
这里及以下 $\sum_{ab=s}$ 在未固定 $s$ 时还对 $s$ 求和。$k=bw$，原来 $(w,N)=1$ 在主项里可去掉，$p\mid N,\ p>Z$ 的总影响被 $O(L/Z)$ 乘固定次对数控制。短模截断 $d\le N^{\delta/10}$ 的总 GRH 误差为 $O(N^{1-.9\delta}L^{O(1)})$。在 $q$ 上展开时直接与 $f(\cdot,b)$ 配对，故这个误差没有再乘所有可能的 $a$ 的个数。长尾的正权控制正是 (V14)，主项恢复可用同一个不等式在局部乘积中插入 $d/\varphi(d)$。现在可把 (S5.4) 截到 $s\le N^{\delta/10}$，以 $|I_i(bw)|\le NL^i/(bw)$ 和 (V14) 控制。

### 1.3　粗糙 Möbius 一阶导数

记 $V_Z=\prod_{p\le Z}(1-1/p)^{-1}$。对 $Y=N/(Xb)\ge N^{.9\delta}$ 有
\[
 \sum_{\substack{w<Y\\P^-(w)>Z}}\mu(w)=O_*(Y),\quad
 \sum_{\substack{w<Y\\P^-(w)>Z}}\frac{\mu(w)}w=O_*(1),\quad
 \sum_{\substack{w<Y\\P^-(w)>Z}}\frac{\mu(w)\log w}w=-V_Z+O_*(1).
 \tag{S5.5}
\]
确实 $\mu 1_{P^->Z}=\mu*1_{P^+\le Z}$。对卷积中光滑因子 $d> N^{\delta/10}$ 仍用 (V14)，即使插入 $\log d$ 因子也可用一半 Rankin 指数吸收。小 $d$ 上对 $\sum_{u\le t}\mu(u)\ll t^{3/4}$ 分部求和，误差均为 $O_*(1)$（第一式归一到 $Y$）。该 Möbius 界由题给 RH，见 [F2_arcs.md (C3)](F2_arcs.md) 的输入。两个完整调和和分别是 $\zeta^{-1}(1)=0$ 和 $-(\zeta^{-1})'(1)=-1$，端点可直接由同一部分和界及 $s\downarrow1$ 验证。乘以 $\sum_{P^+(d)\le Z}d^{-1}=V_Z$ 即得 (S5.5)。

因此 (S5.4) 的内和在 $i=0$ 时是 $O_*(N/b)$，在 $i=1$ 时由
\[
 I_1(bw)=\frac{N}{bw}(L-1-\log b-\log w)-X(\log X-1)
\]
得 $NV_Z/b+O_*(N/b)$。注意导数项的符号为正。又
\[
 C_Z(s)V_Z=\mathfrak S(Ns)(1+O((1+L)/Z)).
\]
汇总时 $\sum_{s}2^{\omega(s)}/s\ll(\log Z)^2$。从 (S5.3) 的全部模数和减去 (S5.4) 即得 (S5.2)。

