# HL0 · Huang–Li 条件归约核验

**判定为有可修补的缺口。** 原文第 16 页式 (18) 的最后一个等号有误。保留移动上限，并在普通分布误差中保留互素限制，就能在原假设下推出每个充分大的偶数有两素数表示。本文另给出平方模数的直接推论和一种只需单端点的分拆。两者都是本次推导，未把它们归给原作者。扭曲分布估计仍是条件，本核验没有证明该估计。

## 1. 核验依据和精确量词

使用 [Huang–Li v2，2022-08-28](https://arxiv.org/pdf/2005.03811)（下称 HL）和 [Moya，Zenodo 21939906，v1.0.0](https://zenodo.org/records/21939906) 的完整 PDF。Moya 文件 MD5 为 `a96872c6c90538314baf3daecb331438`，与记录一致。[Springer 2021](https://link.springer.com/chapter/10.1007/978-3-030-67996-5_17) 是会议论文集章节，页 323–346，公开摘要也说两水平之和大于 1。未能读到付费正文。出版版式 (18) 有同一遗漏是 Moya §2.4 的转述。Moya §7 所写 Corollary 2 在 HL v2 对应 Corollary 1。

令 $L=\log N$，$f_N(n)=\Lambda(n)\mu(N-n)$，$T(y)=\sum_{1\le n\le y}f_N(n)$，$T=T(N-1)$。$\Lambda$ 在 $p^j$ 取 $\log p$，$j\ge1$，其余取零。$\varphi$ 是 Euler 函数。下文各指数固定，误差常数允许依赖这些指数。HL 第 4 页两条定义对任意 $D>0$ 要求

$$
\mathcal E(Q)=\sum_{q\le Q}\max_{y\le N}\max_{(a,q)=1}
 \left|\sum_{\substack{n\le y\\n\equiv a\pmod q}}\Lambda(n)-\frac y{\varphi(q)}\right|
 \ll_D NL^{-D},\qquad Q=N^\theta L^C,
$$

$$
\mathcal D(Q')=\sum_{q\le Q'}\max_{y<N}\max_{(a,q)=1}
 \left|\sum_{\substack{n\le y\\n\equiv a\pmod q}} f_N(n)-\frac{T(y)}{\varphi(q)}\right|
 \ll_D NL^{-D},\qquad Q'=N^\beta .
$$

两个模数和均无外权，对所有正整数模数求和，逐模取最大值和绝对值。扭曲中心为全和除以 $\varphi(q)$。两定义按 $N$ 逐个估计，Goldbach 只用全部充分大的偶数，不能容许无界例外集。HL 第 5 页明确说两者都可只取 $a=N\bmod q$，相应地限 $(q,N)=1$。下文将这两个固定类版本记为 $\mathcal E_N,\mathcal D_N$。这个削弱保留了截点最大值。

- 定理 1 的目标精度为 $NL^{-A}$，$A>0$ 给定。取 $0<\theta<1$，$C=2A+8$，$\beta=1-\theta$。定义中的 $D$ 可另取更大值。
- 推论 1 令 $A=2+\varepsilon/2$，即 $C=12+\varepsilon$，$\varepsilon>0$。
- 若只有纯幂范围 $N^\sigma,N^\beta$，则 $\sigma+\beta>1$ 足以吸收固定的对数损耗。恰等于 1 时不能只凭这两项纯幂直接套用。由 [Bombieri–Vinogradov 的低于半水平形式，见 Cantarini v2 第 2 页](https://arxiv.org/pdf/2607.09110#page=2)，任一固定 $1/2<\beta<1$ 即可，取 $\theta=1-\beta$ 并在它和 $1/2$ 之间留固定余量。只需一个这样的 $\beta$。普通分布一项超半本身并未提供扭曲输入。

## 2. 小约数项的独立复核

令 $m=N-n,\ \alpha=N^\theta$。以 $\Lambda(m)=\sum_{d\mid m}\mu(d)\log(1/d)$ 反演，插入 $\mu^2(m)$，按 $d\le\alpha$ 和 $d>\alpha$ 分成 $S_1,S_2$，得到 HL (12)

$$
G(N)=\sum_{n<N}\Lambda(n)\Lambda(N-n)
=S_1+S_2+O(\sqrt N L^3).
$$

插入平方自由条件只丢掉 $m=p^j,\ j\ge2$，至多 $O(\sqrt N L)$ 个，每项至多 $L^2$。在两侧扣除高次素数幂也只有同阶损失。

记偶数的奇异级数为
$$
\mathfrak S(N)=2\prod_{p>2}\left(1-\frac1{(p-1)^2}\right)
 \prod_{\substack{p\mid N\\p>2}}\frac{p-1}{p-2}.
$$
有 $1\ll\mathfrak S(N)\ll L$。下界由首个收敛正积给出。上界可将 $s$ 个不同奇素因子升序排列，用第 $i$ 个至少为 $i+2$ 及 $s\le L/\log 2$，连乘望远镜界即可。

实际核对了 [Goldston–Yıldırım，第 14–16 页，Lemma 2.1](https://emis.de/ft/19680#page=16) 的 (2.1)–(2.2)、(2.9)–(2.13)。取 $j=1$，则 $p(j)=1,\ \varphi_j(e)=\varphi(e)$ 于平方自由 $e$。若 $M$ 偶，$\log M\ll\log R$，有
$$
\sum_{\substack{e\le R\\(e,M)=1}}\frac{\mu(e)}{\varphi(e)}\log(R/e)
=\mathfrak S(M)+O(e^{-c\sqrt{\log R}}),\qquad
\sum_{\substack{e\le R\\(e,M)=1}}\frac{\mu(e)}{\varphi(e)}
=O(e^{-c\sqrt{\log R}}).
\tag{GY}
$$
改用 $e<R$，首式无端点项，次式至多多出 $1/\varphi(R)$（仅整数 $R$）。由 $r/\varphi(r)=\sum_{d\mid r}\mu^2(d)/\varphi(d)$ 求和及 $\sum_d\mu^2(d)/(d\varphi(d))<\infty$ 得 $\sum_{r\le X}1/\varphi(r)\ll\log(2X)$，也有 $r/\varphi(r)\ll\log(2r)$。

**模数和误差。** 展开 $\mu^2(m)=\sum_{b^2\mid m}\mu(b)$，令 $H=L^{A+4}$，HL 对这个截断用字母 $B$。非零项中 $b,d$ 平方自由，写 $d=te,\ t=(b,d)\mid b,\ (e,b)=1$，则 $z=[b^2,d]=b^2e$。大 $b$ 的总绝对值至多
$$
NL^2\sum_{b>H}\sum_{\substack{d\le\alpha\\ d\ {\rm squarefree}}}\frac1{[b^2,d]}
\ll NL^3\sum_{b>H}\frac{\tau(b)}{b^2}
\ll NL^3\frac{\log(2H)}H\ll_A NL^{-A}.
$$
这里正整数 $m<N$ 中 $z$ 的倍数至多 $N/z$，且 $\sum_{b\le x}\tau(b)=\sum_{uv\le x}1\ll x\log(2x)$。对 $b\le H$ 且 $(z,N)>1$ 固定一个 $p\mid(z,N)$，同余类内有权的 $n$ 只能是 $p^j$，总 $\Lambda$ 权至多 $L$，合计 $O(\alpha HL^2)$。

**需补回的一处限制。** HL 第 14 页 (16) 已有 $(bd,N)=1$，第 14–15 页按 $z$ 合并后，给普通 EH 的误差和必须仍限 $(z,N)=1$。若对所有 $z$ 求和，偶数 $N$ 取 $z=2$，类内只有 2 的幂有权，误差达 $N-O(L)$。保留条件即可。固定 $z$ 唯一确定 $b$ 和 $e$，因为 $\nu_p(z)$ 只能是 0、1、2，至多有 $\tau(b)\le H$ 个 $t$。因此普通误差可直接界为
$$
\ll HL\left(\mathcal E_N(\alpha H^2)+\sum_{z\le\alpha H^2}\frac1{\varphi(z)}\right)
\ll_A NL^{-A}.
$$
第二项补 $n<N$ 取 $y=N-1$ 后的主项差。这里 $\alpha H^2=N^\theta L^{2A+8}$，可取精度 $D=2A+5$。原文用 Cauchy–Schwarz 取 $D=2A+12$ 也足够。

**直接求主项。** 为独立核验 (13)，可直接用 (GY) 计算 HL 引理 3 的有限和，不必依赖引理 2 的移线。主项除以 $N$ 为
$$
\sum_{\substack{b\le H\\(b,N)=1}}\frac{\mu(b)}{\varphi(b^2)}
\sum_{t\mid b}\mu(t)
\sum_{\substack{e\le\alpha/t\\(e,bN)=1}}\frac{\mu(e)}{\varphi(e)}
  \big[\log((\alpha/t)/e)-\log\alpha\big].
$$
因 $\alpha/t\ge N^\theta/H$，(GY) 给内和 $\mathfrak S(bN)+O_{A,\theta}(L^{-A})$，主项与 $t$ 无关。$\sum_{t\mid b}\mu(t)=\mathbf1_{b=1}$，且 $\sum_b\tau(b)/\varphi(b^2)<\infty$，故 $S_1=\mathfrak S(N)N+O_{A,\theta}(NL^{-A})$。

## 3. 式 (18) 与 Moya 修补

由 $\mu^2(m)\mu(m/k)=\mu(m)\mu(k)$（$k\mid m$）及 $d=m/k>\alpha$，设 $K_0=(N-1)/\alpha$，有

$$
S_2=\sum_{k<K_0}\mu(k)
 \sum_{\substack{n<N-\alpha k\\ n\equiv N\pmod k}}
 f_N(n)\log\frac{k}{N-n}.
\tag{18*}
$$

[HL 第 16 页](https://arxiv.org/pdf/2005.03811#page=16) 最后一行换成了 $n<N$，多出 $N-\alpha k\le n<N$。Moya 命题 4.2 取 $N=10,\alpha=2$，禁区的非零项恰为 $(k,n)=(1,8),(3,4)$，各为 $(\log2)^2$。这验证了等号错误，不能由此推定误差的渐近量级。

按 [Moya §§4–7](https://zenodo.org/records/21939906)，非互素 $k$ 每个固定一个 $p\mid(k,N)$，总贡献 $O((N/\alpha)L^2)$。其余令 $y_k=N-\alpha k$，严格小于相当于至多 $\lceil y_k\rceil-1$。记
$$
\Delta_j(k,y)=\sum_{n<y}
 \left(\mathbf1_{k\mid N-n}-\frac1{\varphi(k)}\right) f_N(n)\log^j(N-n),
 \qquad j=0,1.
$$
Moya (5.4)–(5.5) 合写为对每个 $D>0$，
$$
\sum_{\substack{k<K_0\\(k,N)=1}}\big(\log(2k)|\Delta_0(k,y_k)|+|\Delta_1(k,y_k)|\big)
\ll_D NL^{-D}.
\tag{M}
$$
原固定类扭曲假设允许每个 $k$ 选择不同截点。$\log(N-n)$ 在整数区间非负单调，总变差至多 $L$，Abel 求和把加权偏差界为至多 $2L$ 倍的最大无权偏差。故 (M) 无须额外假设。若只知道 $n<N$ 的端点偏差，原换序还差禁区上同样中心化的尾和，见 Moya (8.2)–(8.5)。

替换为除以 $\varphi(k)$ 的全和后，先合并 $\log k$ 和 $-\log(N-n)$ 两个主项再换序，得到
$$
S_2=\sum_{n<N-\alpha}f_N(n)J_N((N-n)/\alpha)+O_A(NL^{-A}),
\qquad J_N(R)=-\sum_{\substack{k<R\\(k,N)=1}}\frac{\mu(k)}{\varphi(k)}
[\log(R/k)+\log\alpha].
$$
取 $\delta=(1-\theta)/2,\ W=\alpha N^\delta=N^{(1+\theta)/2}$。当 $N-n\ge W$ 时有 $R\ge N^\delta$，(GY) 给 $J_N(R)=-\mathfrak S(N)+O_{A,\theta}(L^{-A-1})$。当 $\alpha<N-n<W$ 时直接用 $J_N(R)\ll L^2$，短段至多 $O(WL^3)$。补回全和的代价是 $O(\mathfrak S(N)WL)\ll WL^2$。两项对固定 $\theta<1$ 都是 $O_{A,\theta}(NL^{-A})$，因此得到 HL (17) 和 (22)
$$
S_2=-\mathfrak S(N)T+O_{A,\theta}(NL^{-A}),\qquad
G(N)=\mathfrak S(N)(N-T)+O_{A,\theta}(NL^{-A}).
$$

## 4. 由加权计数得到素数对

先复核 [HL 第 19–22 页](https://arxiv.org/pdf/2005.03811#page=19) 的原路线。对 $|T|\le\sum_{n<N}\Lambda(n)\mu^2(N-n)$ 展开平方自由指标，取 $X=N^{1/4-\eta}$，固定 $0<\eta<1/4$。$b>X$ 部分为 $O(NL/X)$，$b\le X$ 非互素部分为 $O(XL)$，其余模 $b^2\le N^{1/2-2\eta}$ 用 Bombieri–Vinogradov。补无穷和的代价 $\ll N\log(2X)/X$。这些写法保留了 (24)、(25)、(28) 中可被幂余量吸收的对数。于是
$$
|T|\le N\mathcal A(N)+O_A(NL^{-A-1}),\qquad
\mathcal A(N)=\prod_{\substack{p>2\\ p\nmid N}}\left(1-\frac1{p(p-1)}\right).
$$
最小不整除 $N$ 的素数 $\ell\ll L$，因为 $\prod_{p<\ell}p\mid N$ 且 $\sum_{p<x}\log p\gg x$。故 $1-\mathcal A(N)\ge1/(\ell(\ell-1))\gg L^{-2}$。把上界代入 (22)，以 $A=2+\varepsilon/2$ 得 $G(N)\gg N/L^2$。再减去两侧高次素数幂至多 $O(\sqrt N L^3)=o(N/L^2)$，仍为正，才得到两边都为素数。

**接界。** [Oliveira e Silva、Herzog、Pardi，Math. Comp. 83，第 2033 页](https://denisevellachemla.eu/empirical-verification-of-the-even-CG.pdf) 报告计算核验到 $B=4\cdot10^{18}$（含）。HL 与 Moya 都没有给可接上的数值起点。在 $B+2$ 处 $L^{12}\approx3.81347\cdot10^{19}>B+2$，故原推论的普通模数上限此时甚至超过 $N$，渐近吸收对数因子的步骤不能原样用到此处。要覆盖所有偶数，须先证明分布输入，给出它们和辅助估计的有效范围和常数，量化主项压过总误差与高次幂的起点，再与计算核验接上或补验空档。

## 5. 平方模数与猜想的强度

对任意固定 $\beta>0$，上述 $\ell$ 满足 $\ell^2\le N^\beta$（$N$ 充分大）。在 $n\equiv N\bmod\ell^2$ 上 $\mu(N-n)=0$，而 $\varphi(\ell^2)\ll L^2$，故
$$
\max_{y<N}|T(y)|\le\varphi(\ell^2)\mathcal D_N(N^\beta)\ll_D NL^{-D}
$$
（在输入中取 $D+2$）。这既适用于全类版也适用于固定类版，若预先只准平方自由模数，此证法失效。Moya 的 (M) 也包含这个平方模数，只能直接控制相应移动点，但补长 $\alpha\ell^2$ 的短尾就能得 $T\ll_D NL^{-D}$。

令
$$
U_N(Q)=\sum_{\substack{q\le Q\\(q,N)=1}}\max_{y<N}
\left|\sum_{\substack{n\le y\\ n\equiv N\pmod q}} f_N(n)\right|.
$$
则 $|U_N(Q)-\mathcal D_N(Q)|\ll L\max_{y<N}|T(y)|$（$Q\le N$）。反向 $U_N$ 中的 $q=1$ 已包含这个全和。因此当 $Q=N^\beta,\ 0<\beta<1$ 时，两种固定类形式在任意对数幂精度族意义下等价。未中心化的 $U_N$ 中非平方自由模数自动为零。对 (18*) 直接按单调权分部即得 $|S_2|\ll L U_N(N^{1-\theta})+N^{1-\theta}L^2$，这给出独立交叉核验。

故固定 $\beta>1/2$ 的上述扭曲假设配已知普通分布定理可推出对任意 $A>0$ 有
$$
G(N)=\mathfrak S(N)N+O_{A,\beta}(NL^{-A}).
$$
这包含 [HL (1)](https://arxiv.org/pdf/2005.03811#page=2) 所述二元 Hardy–Littlewood 猜想。由 (22) 得到的 $G(N)\sim\mathfrak S(N)N\iff T=o(N)$ 是在分布条件之下的等价。未得到这些结论反推扭曲分布的命题。

[固定平移 Hardy–Littlewood–Chowla 的表述](https://arxiv.org/pdf/2610.20242#page=2) 及 [Murty–Vatwani (1.2)–(1.4)](https://mrammurty-ai.github.io/TwinPrimes-Parity.pdf#page=3) 中的 $n+h$ 与 $N-n$ 有不同的斜率与参数依赖。平方模数推出反射型 $\Lambda$–$\mu$ 混合相关的逐点任意对数幂节省。普通 EH 只有素数分布项。这里没有证明与通常固定平移 Chowla 或普通 EH 的互推或严格强弱。扭曲假设通过固定类和分部求和蕴含 [Cantarini v1 猜想 6](https://arxiv.org/pdf/2607.09110v1#page=5) 的两种同端点估计（取相同 $N$ 范围）。[v2 第 3 页](https://arxiv.org/pdf/2607.09110#page=3) 研究的带符号加权平均容许不同加法参数之间消去，不能直接替代逐点界。

## 6. 独立变式：将移动上限放到普通分布一侧

以下是单独的充分条件推导。它不把 (18*) 中的 $n<N-\alpha k$ 放宽。固定 $1/2<\beta<1$，取 $K=N^\beta,\ \alpha=N/K,\ \theta=1-\beta$。由 $\Lambda(m)=\sum_{dk=m}\mu(d)\log k$，仍乘 $\mu^2(m)$。这次根据 $k\le K$ 与 $k>K$ 切分，得到
$$
G(N)=Y(N)+V(N)+O(\sqrt N L^3+KL^2),
$$
$$
Y(N)=\sum_{\substack{k\le K\\(k,N)=1}}\mu(k)\log k
  \sum_{\substack{n<N\\n\equiv N\pmod k}} f_N(n),\qquad
V(N)=\sum_{d<\alpha}\mu(d)
 \sum_{\substack{n<N-Kd\\n\equiv N\pmod d}}
 \Lambda(n)\mu^2(N-n)\log\frac{N-n}{d}.
$$
这里 $KL^2$ 来自去掉非互素 $k$。当 $k\le K$ 时已无关于 $m$ 的额外截点，当 $k>K$ 时恰为 $m>Kd$。

**无条件估计 $V$。** 展开 $\mu^2$，按第 2 节取 $H=L^{A+4}$，大 $b$、非互素项和模数重数的界完全相同。对固定 $d$，权 $\mathbf1_{0\le n<N-Kd}\log((N-n)/d)$ 非负、单调不增且至多 $L$。部分求和用普通分布的最大截点误差乘 $O(L)$。所有模数 $z\le\alpha H^2$ 均在固定小于 $1/2$ 的幂水平内，故用 Bombieri–Vinogradov。普通主项是
$$
\sum_{\substack{b\le H\\(b,N)=1}}\mu(b)
 \sum_{\substack{d<\alpha\\(d,N)=1}}
 \frac{\mu(d)}{\varphi([b^2,d])}\int_{Kd}^{N}\log(u/d)\,du .
$$
积分与有限和互换，仍令 $d=te$，在 $K<u<N$ 时，被积函数为
$$
\sum_{\substack{b\le H\\(b,N)=1}}\frac{\mu(b)}{\varphi(b^2)}
\sum_{t\mid b}\mu(t)
\sum_{\substack{e<R\\(e,bN)=1}}
\frac{\mu(e)}{\varphi(e)}[\log(R/e)+\log K],
\qquad R=\frac{u}{Kt}.
$$
若 $u\ge K\sqrt\alpha=N^{(1+\beta)/2}$，有 $R\ge\sqrt\alpha/H$，故 (GY) 给出内和 $\mathfrak S(bN)+O_{A,\beta}(L^{-A})$，按 $t$ 求和又只剩 $b=1$ 的主项。其余区间内和为 $O(L^2)$（$R\le1$ 为空和），外层绝对系数总和有界，故短段和补足主项的总误差 $O(K\sqrt\alpha L^2)$ 有幂节省。这证明对每个固定 $A>0$，
$$
V(N)=\mathfrak S(N)N+O_{A,\beta}(NL^{-A}),\qquad
G(N)=\mathfrak S(N)N+Y(N)+O_{A,\beta}(NL^{-A}).
$$

因此若只证充分大偶数有表示，可以瞄准下面这一条充分估计
$$
\boxed{\displaystyle
\sum_{\substack{2\le q\le N^\beta\\(q,N)=1}}
\log q\left|\sum_{\substack{n<N\\n\equiv N\pmod q}}
 \Lambda(n)\mu(N-n)\right|=o(N)
\quad(N\longrightarrow\infty,\ 2\mid N).}
$$
它直接给出 $|Y|=o(N)$，不要求单独控制所有截点，不含中心项，也不需另一个 $\log(N-n)$ 权。非平方自由 $q$ 自动无贡献。第 5 节的 $U_N=o(N/L)$ 已足以推出它。即使只假设原中心化固定类在 $y=N-1$ 有任意对数幂节省，也可同样在该端点用平方模数消去中心。这个变式没有证明所需估计，也没有声称它是必要条件或首创。

## 7. 有限复核范围

配套脚本 `verify_HL0.py` 将 $\log p\log r$ 的乘积按无序素数对收集整数系数。在偶数 $4\le N\le200$ 和每个 $3/2,2,5/2,\ldots,N-1/2$ 的截点上，逐一核对 (18*) 和第 6 节切分的有限恒等式（保留非互素项和平方自由指标），各 19,899 组通过。它同时单列 $N=10,\alpha=2$ 的两个多余项。有限复核不涉及渐近假设是否为真。
