# 对每个偶数的因子分解计数和一次下尾假设

只把任务书允许的 Dirichlet GRH 当作已知解析输入。所有关于 $N$ 的估计都对每个充分大的偶数成立。随机性只来自给定 $N$ 后的一次有限染色。没有排除任何例外中心。

## 1. 计数和结论

令 $x=\sqrt N,\ L=\log N,\ K=\lceil x/L\rceil$。把
$$D=\{2,3,\ldots,N-1\}$$
中的**所有整数**独立均匀地染成 $K$ 色。遍历素数 $p\le N-2$，记 $m=N-p$。按以下规则累计 $Z$。

* 如果 $m$ 没有非平凡正整数分解，记 1 次。
* 有分解时，对每个 $m=rs,\ r,s\in D,\ r<s$，若 $r,s$ 同色就记 1 次。此处没有对 $r,s$ 的素性或互素性要求。重复命中逐次计数。若只有 $r=s$ 的分解则记 0 次。

记 $E$ 为染色前第二条中可试的分解总数，$\mu=E/K$。这两个量均可仅枚举 $r<s$ 并检验 $N-rs$ 是否为素数而求得。设 $R$ 为 $N$ 的有序素数配对数。下面将证明
$$\begin{aligned}
 &xL/\log L\ll\mu\ll xL,\qquad \mathbb EZ=R+\mu,\qquad
 \operatorname{Var} Z=(1-1/K)\mu,\\
 &\Pr(Z=0)\le \exp(-c x/\log L),\\
 &\text{对任意 }\lambda>0,\quad
 R\ge\frac{-\log\mathbb E e^{-\lambda Z}-C x\sqrt L(\log L)^3}{\lambda}.
\end{aligned}\tag{1}$$
常数 $c,C>0$ 绝对。前两行不给出 $R>0$。

**额外假设 (T)** 为对每个充分大的偶数都有
$$\Pr(Z=0)\le \exp(-\mu/L^{1/4}).\tag{T}$$

取 $\lambda=\mu/L^{1/4}$，则 $\mathbb E e^{-\lambda Z}\le2e^{-\lambda}$，由 (1) 得
$$R\ge1-\frac{C x\sqrt L(\log L)^3+\log 2}{\mu/L^{1/4}}
 \ge 1-O\left(\frac{(\log L)^4}{L^{1/4}}\right)>0.$$
也可以只要求 $-\log\Pr(Z=0)/(x\sqrt L(\log L)^3)\longrightarrow\infty$，约定 $-\log0=+\infty$。这时用第 4 节的事件直接推出 $R>0$。两个条件都未得到证明。

## 2. 已证的均值与方差

作简单图 $G$，顶点为 $D$，边为 $r<s$ 且 $N-rs$ 是素数的点对。每条边对应唯一的 $p$ 和一次候选分解。不同的边即使共用一个顶点，同色指示量仍两两独立。固定公共顶点的颜色即可验证，两个事件同时发生的概率为 $1/K^2$。因此
$$Z=R+\sum_{e\in G} X_e,\qquad \mathbb E X_e=1/K.$$
这给出 (1) 中的两条矩恒等式和 Chebyshev 上界。没有用到任何关于 $R$ 的猜想。

给出 $E$ 的下界。取 $N^{1/3}\le r\le N^{0.45}$ 且 $(r,N)=1$，在 $N/3\le p\le N/2$ 中取 $p\equiv N\bmod r$。每个这样的 $p$ 给一个 $s=(N-p)/r\in D$，且 $s>x>r$。由本目录 jlgb_theorem.md 第 2 节证明的 GRH 估计，误差为 $O(N^{0.51}L^2)$，而主项至少为常数乘 $N^{0.55}/L$，故对每个 $r$，这类素数至少有 $cN/(L\varphi(r))$ 个。由容斥，
$$\sum_{\substack{N^{1/3}\le r\le N^{0.45}\\(r,N)=1}}\frac1r
=\frac{\varphi(N)}N(0.45-1/3)L+O(\tau(N)N^{-1/3})\gg L/\log L.$$
事实上 $\varphi(N)/N\gg1/\log L$，只需对 $\ell\le L^2$ 用素数倒数和，对整除 $N$ 的更大素数用个数 $O(L)$。$\tau(N)\ll_\epsilon N^\epsilon$ 由 $j+1\le\ell^{\epsilon j}$ 对充分大素数 $\ell$ 成立及处理有限个小素数得到。于是 $E\gg N/\log L$，即 $\mu\gg xL/\log L$。

另有 $E\ll N$。固定 $r\le x$，若 $(r,N)>1$ 至多有一个 $s$。否则对 $1\le s\le N/r$ 筛去 $N-rs$ 被 $\ell\le N^{1/1000}$ 整除的类，对 $\ell\nmid r$ 恰有一类。用 jlgb_positive.md 第 3 节的上界筛，另加 $N-rs$ 本身为小素数的例外，得到
$O\left(\frac{N}{L\varphi(r)}+N^{0.3}+N^{1/1000}\right).$
这里用到了 $\prod_{\ell\le y}(1-1/\ell)\ll1/\log y$，它直接来自欧拉积的倒数包含全部 $n\le y$ 的调和和式。对 $r$ 求和，用 $\sum_{r\le t}1/\varphi(r)\ll\log(2t)$（见第 3 节）即得。

### 2.1. 不依赖素数对的指数上界

取 $B=10L$，$\mathcal R$ 为 $[B,2B]$ 内不整除 $N$ 的素数。由素数定理，$|\mathcal R|\asymp L/\log L$，因为整除 $N$ 的这类素数至多 $L/\log B$ 个。令整数 $s$ 取遍区间 $J=[N/(5B),N/(4B)]$，记
$d_s=\#\{r\in\mathcal R:N-rs\text{ 为素数}\}.$
这里 $N-rs$ 位于 $[N/2,4N/5]$，且 $s>x$。固定 $r$ 用 GRH 等差数列估计，区间长度为 $r|J|$，所以
$\sum_{s\in J}d_s\asymp |\mathcal R|\, |J|/L\asymp N/(L\log L).$
对不同 $r,r'\in\mathcal R$，两式 $N-rs,N-r's$ 要同时为素数。对 $\ell\le N^{1/1000}$，它们合计禁用两类，只有 $\ell\mid Nrr'(r-r')$ 时减为一类。这包括 $\ell=2$。用已有上界筛，长度改为 $|J|$，得同时成立的 $s$ 数至多
$O\left(\frac{|J|}{L^2}
\prod_{\ell\mid Nrr'(r-r')}(1-1/\ell)^{-1}+N^{0.3}\right)
\ll |J|\log L/L^2.$
最后一步把素因子在 $L^2$ 处分段，用 $|Nrr'(r-r')|\le N(2B)^3$。故 $\sum d_s^2\ll N/(L\log L)$，由 Cauchy 得至少 $cN/(L\log L)$ 个不同的 $s$ 有邻居。为每个这样的 $s$ 固定一个相邻 $r$。给定 $\mathcal R$ 的颜色，所选边命中条件相互独立，每条概率为 $1/K$。即使完全放弃其他命中，全部落空的概率也至多
$\left(1-1/K\right)^{cN/(L\log L)}\le\exp(-c' x/\log L).$
这一步直接推进 (T) 的上界，对每个中心独立成立。它没有给出所需的更大指数。

## 3. 给每个尺度分配颜色

关键是证明确有足够多的染色能同时排除全部非平凡分解。下面给出对每个 $N$ 一致的估计
$$\Pr\{\text{$G$ 中所有边异色}\}\ge \exp[-C x\sqrt L(\log L)^3].\tag{2}$$

令 $U=e^{\sqrt L}$，先给每个不超过 $U$ 的顶点指定一个专属颜色，至多用 $U$ 种，代价（负对数概率）至多 $U\log K$。对 $U<r\le x$ 按 $t_j=x2^{-j}$ 分到 $(t_j/2,t_j]$，只取 $t_j>U$ 的块。每块用一套 $k_j=\lceil t_j(\log L)^3/\log^2 t_j\rceil$ 种颜色，各块之间以及与先前的颜色均不交。它们总共用 $O(x(\log L)^3/L^2)=o(K)$ 种颜色。这里和下文多次使用 $\sum_{U<t_j\le 2w}t_j/\log^2 t_j\ll w/\log^2 w$，$w\ge U$，在 $\sqrt w$ 处分段、分别求几何级数即可。

在一块中令 $Y=t_j^{1/1000}$，记 $A_j(u)$ 为没有 $\ell\le u$ 的素数整除 $N-r^2$ 的顶点数，$2\le u\le Y$。记 $G_j^0$ 为其中 $u=Y$ 时这些顶点诱导的图。用 jlgb_positive.md 第 3 节证明的上界筛公式 (3) 和其中对 $(N/\ell)$ 的倒数和估计，可得
$$A_j(u)\ll t_j\frac{\log L}{\log u},\qquad
 \Delta(G_j^0)\ll t_j\frac{(\log L)^2}{\log^2 t_j}.\tag{3}$$
这里的顶点包括合数。第一式只禁用 $r^2=N\bmod\ell$ 的根，取 $\ell\le u$ 且 $\ell\nmid 2N$。根数是 $1+(N/\ell)$。第二式对固定顶点 $d$，在 $\ell\le Y,\ \ell\nmid 2Nd$ 时还禁用 $N/d\bmod\ell$，它与上述根不同，因为 $\ell\nmid N-d^2$。这些新类的素数倒数和至少为 $\log\log Y-\log\log L-O(1)$，只需使用 $\ell>L^{10}$，此区间中整除 $2Nd$ 的素因子倒数和可忽略。不同的本块顶点满足 $N-rd\ge\max(r,d)|r-d|\ge t_j/2>Y$，因而没有误删等于小素数的边。上界筛中的计数长度改成 $t_j$，截断改成 $t_j^{0.05}$，余项 $O(t_j^{0.3})$ 在所有块上均可吸收。$\log Y=(\log t_j)/1000\ge\sqrt L/1000$ 保证前述界一致。

在每个块内，有小素因子的点按 $(\ell_r,r\bmod\ell_r)$ 分组，$\ell_r$ 是整除 $N-r^2$ 的最小素数（差为零取 2）。每个素数最多两组，同组无边，因为 $N-rs$ 也被 $\ell_r$ 整除且大于它。给每组专用 $\lfloor k_j/(16\ell_r^2)\rfloor\ge k_j/(32\ell_r^2)$ 种颜色，合计不到 $k_j/2$。图 $G_j^0$ 用剩下的颜色贪心染色，因 (3)，每步至少 $k_j/4$ 种选择。故中段染色所需概率的负对数至多
$$\sum_j O\left(t_j\log(32K/k_j)+t_j+\int_2^Y A_j(u)\frac{du}{u}\right)
\ll x(\log L)^2.$$
其中用到了 $\sum_j (j+1)t_j\ll x$。

对每个 $s>x$，边的另一端必有 $r<N/s\le x$。先禁用所有与 $(U,N/s]$ 相交的中段块的颜色。若 $s<N/U$，所禁颜色至多 $O((N/s)(\log L)^3/\log^2(N/s))$，否则为零。对所有 $s$ 求和，代价的分子至多 $O(N(\log L)^3/\sqrt L)$，可按 $N/s$ 所在的二进块求和，使用 $\sum_{j:\,t_j>U}1/\log^2 t_j\ll1/\log U$。

对于 $r\le U$ 的顶点，只禁用确实与 $s$ 相邻的顶点的专属颜色。固定 $r$ 后按 $p\equiv N\bmod r$ 数素数。若 $(r,N)>1$ 则至多一个可能值，否则用前述 GRH 估计求上界。所有这类边的总数至多
$$O\left(\frac NL\sum_{r\le U}\frac1{\varphi(r)}+U N^{0.51}L^2\right)\ll N/\sqrt L.$$
用 $r/\varphi(r)=\sum_{d\mid r}\mu_{\rm Mob}(d)^2/\varphi(d)$ 和 $\sum_d\mu_{\rm Mob}(d)^2/(d\varphi(d))=\prod_\ell(1+1/(\ell(\ell-1)))<\infty$ 即得所需调和上界。这里 $\mu_{\rm Mob}$ 为莫比乌斯函数。

每个大端禁用的颜色数 $b_s=o(K)$，且两大端之间没有边。因此增加的负对数至多
$$2\sum_{s>x} b_s/K\ll N(\log L)^3/(K\sqrt L)\ll x\sqrt L(\log L)^3.$$
合并即得 (2)。

## 4. 转成正下界，及条件的逻辑含义

在 (2) 的事件上，所有非平凡分解贡献同时消失，$Z=R$。保留它在 $\mathbb E e^{-\lambda Z}$ 中的贡献就得到 (1)。只用两阶矩可以把失败概率压到 $1/\mu$，第 2.1 节另外利用不同大因子把它压到指数级。两两独立不足以使用独立 Bernoulli 的乘积公式，例如一个三角形上三边同时同色的概率为 $K^{-2}$，不是 $K^{-3}$。因此没有从方差推出 (T)。

**一般集合上的严格放宽。** (T) 没要求不同染色共用见证，也没要求任何一次命中来自素数。将补数集合替换为一般整数集合 $\mathcal B$，用相同的分解规则和 $\mu_{\mathcal B}=E_{\mathcal B}/K$。含素数必满足 (T)，反向即使在纯奇合数、集合大小与素数集同阶、分解总量与上述真实上界同阶且失败概率严格为正时也不成立。

具体取 $a=\lfloor N^{1/5}\rfloor$，令
$$\begin{aligned}
\mathcal B_0&=\{ij:3\le i<j\le a,\ i,j\text{ 为奇数}\},\\
\mathcal B_1&=\{rq:a/2\le r\le a,\ r\text{ 为奇数},
\quad q\text{ 为素数},\ N/(2a)\le q\le 3N/(4a)\}.
\end{aligned}$$
令 $\mathcal B=\mathcal B_0\cup\mathcal B_1$。第二组中 $q>a^2$ 唯一，因此 $|\mathcal B|\asymp N/L$。每个 $rq$ 的非平凡无序因子对恰为 $(d,qr/d)$，$d\mid r,\ d>1$。第二组因子对总数 $E_1\asymp N$，因为区间内奇数 $r$ 的 $\sum(\tau(r)-1)\asymp a\log a$，下界只需数奇数 $3\le d\le\sqrt a$ 的奇倍数，上界用全部倍数。第一组不超过 $a^2$，因子对总数至多 $O(a^2\log a)=o(N)$。

第一组全部落空迫使区间 $[3,a]$ 内奇数的颜色两两不同。固定不超过 $a^2$ 的所有颜色，第二组对应的大因子 $s=qr/d$ 都大于 $a^2$。若 $s$ 在第二组有 $j_s$ 个不同小邻居，其颜色须同时避开这 $j_s$ 种颜色。不同 $s$ 独立，$\sum j_s=E_1$，所以
$$0<\Pr(Z_{\mathcal B}=0)\le \exp(-E_1/K)\le\exp(-\mu_{\mathcal B}/L^{1/4}).$$
严格正性可以把不超过 $a^2$ 的点全部染成不同颜色，剩余点用一个新颜色，因 $a^2+1<K$。这给出一个显式反例，说明仅凭空事件的上界和矩的规模，不能对一般集合断言存在素数。

**真实中心上的逻辑界线。** 对真实补数 $N-p$，哥德巴赫推出 (T)，而 (2) 和均值尺度的下界在 GRH 下给反向推论。因此在相同 GRH 背景下不能主张两条真实整数命题逻辑上严格不等价。

**对影子的检验。** 记 $P$ 为真实素数指示函数，$B_c(m)$ 为上面计数规则中的同色非平凡分解数。真值取 $u=f=P$，带符号延拓为
$$Z_c(u,f)=\sum_{n+m=N,\ n,m\ge2}u(n)(f(m)+B_c(m)).$$
分解中每个真因子使用未扭转的常数函数 $1$，每个因子对只计一次。失败事件在带符号情形取 $Z_c(u,f)\le0$，(T) 的参照尺度 $\mu$ 固定由真实整数图算出。在 (2) 的整个事件上，只要 $u$ 支撑在真正素数上，$Z_c(u,f)=\sum u(n)f(N-n)$。任何抹去目标质量的子集、完全积性权、随机积性权、只改合数端的带符号权（包括 v3 的构造）都在那里失败，故其失败概率至少为 $\exp[-C x\sqrt L(\log L)^3]>\exp[-\mu/L^{1/4}]$。若用行权删除真配对，同样成立。这不要求重证任何影子结论。

**尚缺的步骤。** 真实的非平凡因子对已独立保证了很大的均值与方差，却也可以同时全部不命中。若仅研究这些因子对，(2) 表明无法证明所需的下尾估计。必须证明涉及全部分解规则的 (T) 或有同等作用的独立估计。这个文件给出了条件蕴涵及其精确缺口，没有解决无条件的逐中心问题。
