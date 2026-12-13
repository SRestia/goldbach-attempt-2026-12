# 第二轮研究笔记：素数与莫比乌斯函数的相关估计

## 0. 结论与边界

下文按任务书把 GRH 作为给定前提。第一轮的平方倍数覆盖假设已弃用。本轮采用一个关于真实素数的均方估计。证明了逐点主项、相关估计的几乎处处情形，以及一个对每个中心成立的频率范围。尚未得到对全部大偶数的无条件相关上界。

下文中的 \(N,X\) 趋于无穷，\(L=\log N,\ \ell=\log L\)，对数为自然对数。\(e(t)=\exp(2\pi it)\)。\(\vartheta(n)\) 表示单点权，在奇素数处取 \(\log n\)，其余整数处取零。所有 \(O_\epsilon\) 中的 \(\epsilon>0\) 可以任意小。出现多次时，可以把中间指数取得更小，再把有限次损失吸收进最后的 \(\epsilon\)。

## 1. 研究对象与正面推论

对每个偶数 \(N\) 定义

\[
 V_d(N)=\max_{d\le y\le N/d}
 \left|\sum_{y<m\le N/d}\mu(m)\vartheta(N-dm)\right|,\qquad
 V(N)=\sum_{d\le\sqrt N}d V_d(N)^2.
\]

偶数 \(d\) 的项消失。这里既不要求 \(m\) 为素数，也不预先筛到只剩素数的范围。检验的是移位素数与 \(\mu\) 在一族等差数列中的截断相关。提出一个足够的具体估计

\[
 \tag{H} V(N)\le 48\,\frac{N^2}{\log^3 N}
 \quad\text{对所有充分大的偶数 }N.
\]

定义

\[
 R(N)=\sum_p\vartheta(p)\vartheta(N-p),\qquad
 \mathfrak S(N)=2\prod_{p>2}\left(1-\frac1{(p-1)^2}\right)
 \prod_{\substack{p\mid N\\p>2}}\frac{p-1}{p-2}.
\]

**本轮定理。** 在给定的 GRH 下，对每个充分大的偶数都有

\[
 \tag{1}
 R(N)\ \ge\ \mathfrak S(N)N
 -\frac12\sqrt{V(N)K(N)}
 -O\left(\frac{N}{L^{1/30}}\right),\qquad
 K(N)=\sum_{\substack{d\le\sqrt N\\2\nmid d}}
 \frac{\log^2(N/d^2)}d=\frac{L^3}{12}+O(L^2).
\]

而且

\[
 \tag{2} \sum_{X/2<N\le X,\ 2\mid N}V(N)\ll_\epsilon X^{5/2+\epsilon}.
\]

因此 (H) 蕴含 \(R(N)\ge(\mathfrak S(N)-1-o(1))N\)。用
\(\prod(1-t_i)\ge1-\sum t_i\) 和
\(\sum_{p>2}1/(p-1)^2\le\sum_{j\ge1}1/(4j^2)=\pi^2/24\)
即可得 \(\mathfrak S(N)-1\ge 1-\pi^2/12>0\)。若不使用平方倒数和的精确值，也可将 \(j\ge3\) 那部分用积分上界，得 \(\mathfrak S(N)\ge9/8\)。每个有序配对的权至多为 \(L^2\)，故得到正比例的未加权有序配对下界。

由 (2)，固定任意 \(A>0\)，在每个区间 \((X/2,X]\) 内，除 \(O_{A,\epsilon}(X^{1/2+\epsilon})\) 个中心以外，均有 \(V(N)\le N^2/\log^A N\)。这是对相关估计本身的证明。第 6 节还给出全体中心上的部分频率结果。

(H) 要求对各个 \(d\) 分别取任意尾段，再对截断相关作平方求和。一个中心有一个素数配对，既不给出正比例配对下界，也不给出这些截断和的上界。这里没有建立从 \(G\) 反推 (H) 的论证，也不宣称已经解决固定算术命题之间的形式独立性问题。本轮可独立核验的进展是 (1)、(2) 和第 6 节的部分情形。

## 2. 两端合并的精确公式

对每个正整数 \(n\) 有

\[
 \tag{3}
 2\Lambda(n)=\sum_{\substack{dm=n\\d<m}}
 (\mu(d)-\mu(m))\log(m/d).
\]

事实上，先对全部 \(d\mid n\) 求和
\(\mu(d)(\log(n/d)-\log d)\)。当 \(n>1\)，由 \(\sum_{d\mid n}\mu(d)=0\) 以及 \(\Lambda=\mu*\log\) 得 \(2\Lambda(n)\)，再将互补因子配在一起。\(n=1\) 时分式两边为零。关键输入是未加权的 \(\mu\)、常函数 \(1\) 和真实的 \(\log\)。

置

\[
 M(N)=\frac12\sum_{d<m}\mu(d)\vartheta(N-dm)\log(m/d),
 \qquad
 B_d(N)=\sum_{m>d}\mu(m)\vartheta(N-dm)\log(m/d).
\]

各和只取 \(dm<N\)。由 (3)，

\[
 \tag{4}
 R(N)=M(N)-\frac12\sum_d B_d(N)-Q(N),
\]
其中
\(Q(N)=\sum_{a\ge2,\ p^a<N}\log p\ \vartheta(N-p^a)\)
是高次素数幂的贡献，\(0\le Q(N)\ll \sqrt N L^3\)。因为 \(N\) 偶，素数 2 的各次幂不会对这里的和产生贡献。

把 \(\log(m/d)\) 写成 \(\int_d^m dt/t\)。得到
\[
 |B_d(N)|\le \log(N/d^2)V_d(N),\qquad
 \sum_d|B_d(N)|\le\sqrt{K(N)V(N)}.
\]
对 \(K\) 直接部分求和即可得到 (1) 中的首项。先在每个相关和内部保留两个序列的乘积以及符号。之后才使用 Cauchy 不等式。还可以用另一种充分条件
\[
 W(N)=\sum_{d\le\sqrt N}d\,|B_d(N)|^2,\qquad
 \sum_d|B_d(N)|\le
 \sqrt{W(N)\left(L/4+O(1)\right)} .
\]
故 \(W(N)\le16N^2/L\) 也是足够条件。由 \(W\le L^2 V\) 得到该估计的几乎处处情形。

余下的任务为独立评价 \(M(N)\)，以及研究 \(V(N)\) 的分布。选择这条涉及未加权对数的路线，是因为系数在 \(m=d\) 处恰好为零，有机会严密处理分界处，同时未知项有独立的群特征与傅里叶均方估计。

## 3. 本文使用的 GRH 推论

本节给出推导以说明一致性。所用前提是全体狄利克雷 \(L\) 函数满足 GRH，不只需要 \(\zeta\) 的 RH。

### 3.1 倒数界和素数等差数列估计

对任意模 \(q\) 的特征 \(\chi\)，固定 \(0<\eta<1/4,\ \epsilon>0\)，当 \(\Re s\ge1/2+\eta\) 时，
\[
 \tag{5}
 |1/L(s,\chi)|\ll_{\eta,\epsilon}(q(3+|\Im s|))^\epsilon.
\]
对主特征可先用 \(F=(s-1)L(s,\chi)/s\) 去除极点，其余用 \(F=L\)。由周期和分部求和，非主 \(L\) 在固定正实部条带中有关于 \(q(3+|t|)\) 的多项式界。主特征用 \(\zeta\) 的去极点积分公式与有限欧拉因子。GRH 保证在 \(\Re s>1/2\) 内可取 \(\log F\)。若按开带解释 GRH，边线无零用欧拉积不等式 \(3+4\cos u+\cos 2u\ge0\) 分别施于 \(\zeta,L(s+it,\chi),L(s+2it,\chi^2)\) 即可。唯一剩下的非主实特征在 \(s=1\) 的情形，若 \(L(1,\chi)=0\)，则 \(\zeta(s)L(s,\chi)\) 在 \(\Re s>0\) 全纯，系数 \(\sum_{d\mid n}\chi(d)\) 非负且平方项至少为 1。将其在 \(s=2-z\) 处按 \(z\) 展开，取 \(z=3/2\)，非负换序会得到平方项的调和级数收敛，矛盾。

在圆心 \(2+it\)、半径 \(3/2-\eta/4\) 上，\(\Re\log F\ll_\eta\log(q(3+|t|))\)。中心处 \(\log F\) 可由欧拉积确定且有界。对中心化的对数 \(f\)，若 \(\Re f\le B\)，对 \(f/(2B-f)\) 用 Schwarz 引理可控制内圆上的 \(|f|\)。在半径 \(3/2-\eta/2\) 内得到 \(O_\eta(\log(q(3+|t|)))\)。在半径 \(3/4\) 内由欧拉积有 \(O(1)\)。三圆定理用于中间半径 \(3/2-\eta\) 给出 \(|\log F|\ll_\eta\log^{1-c_\eta}(q(3+|t|))\)，其中 \(c_\eta>0\)。指数化即得 (5)。

对 \(-L'/L\)，取上述圆的边距为 \(1/\log Z\)，再用 Cauchy 估计，在 \(1/2+1/\log Z\le\sigma\le2\) 有去极点后的界 \(O(\log^2 Z\log(q(3+|t|)))\)。截断 Perron 公式从 \(1+1/\log Z\) 移至这条线，取高度 \(Z^3\)，对半整数端点 \(2\le y\le Z\) 可统一得到
\[
 \sum_{n\le y}\Lambda(n)\chi(n)
 =1_{\chi\ {\rm principal}} y+O(\sqrt Z\log^5(2qZ)).
\]
截断误差可由每项的
\((y/n)^{1+1/\log Z}\min(1,(Z^3|\log(y/n)|)^{-1})\)
乘 \(\log(2n)\) 求和，半整数端点保证靠近 \(y\) 的部分也足够小。由正交性及去掉素数幂，\(q\le Z,(a,q)=1\) 时
\[
 \tag{6}
 \sum_{\substack{n\le y\\n\equiv a\bmod q}}\vartheta(n)
 =y/\phi(q)+O(\sqrt Z\log^5(2Z)).
\]
同法由 (5) 对 \(\mu\chi\) 求和，任意 \(t\ge1\) 有
\[
 \tag{7}
 \sum_{u\le t}\mu(u)\chi(u)\ll_\epsilon t^{1/2+\epsilon}q^\epsilon.
\]

### 3.2 不相交区间的平方变差

对于任意一族两两不交整数区间 \(\mathcal I\subset[1,M]\)，有
\[
 \tag{8}
 \sum_{I\in\mathcal I}\left|\sum_{m\in I}\mu(m)\chi(m)\right|^2
 \ll_\epsilon M(Mq)^\epsilon .
\]

证明要点是非固定长度的短区间也可以同时处理。取 \(\sigma=1/2+\eta\)，\(0<u\le1\)。由 Mellin–Plancherel，
\[
 \int_0^\infty\left|\sum_{x<m\le xe^u}\mu(m)\chi(m)\right|^2
 x^{-2\sigma}\frac{dx}{x}
 =
 \frac1{2\pi}\int_{\mathbb R}
 \left|\frac{e^{u(\sigma+it)}-1}{(\sigma+it)L(\sigma+it,\chi)}\right|^2dt
 \ll_{\eta,\rho}q^{2\rho}u^{1-2\rho}.
\]
这里 \(0<\rho<1/2\)，最后一步用 (5) 和 \(\min(u,(1+|t|)^{-1})\)。恒等式可先在实部大于 1 证明，与任意光滑紧支的对数坐标测试函数配对后移线。测试函数的变换任意次幂衰减，右侧的变换属于 \(L^2\)，故移线给出所需的 \(L^2\) 恒等式。

先看 \([B,2B]\) 内的区间。在对数坐标将全部二进网格平移同一个 \(\theta\in[0,1]\)，网格宽度 \(u=1,1/2,\ldots\) 取到最细宽度介于 \(1/(16B)\) 与 \(1/(8B)\) 之间。每个最细格至多含一个整数。把各原区间按包含的整数替换为连续最细格，再分成每层至多两个完整二进格。对不相交的原区间，使用的格不重复。Cauchy 不等式损失 \(O(\log(2B))\)，之后用每层所有与目标块相交的格的平方和作上界。对 \(\theta\) 平均，每层上界至多
\[
 O\left(u^{-1} B^{2\sigma}q^{2\rho}u^{1-2\rho}\right)
 \ll B^{1+2\eta+2\rho}q^{2\rho}.
\]
再按 \(B\) 分层并吸收对数，得到 (8)。乘以 \(m/M\) 或任何统一有界且全变差有界的权也成立，逐区间分部求和并选取最大前缀即可。


## 4. 对每个偶数证明短因子主项

这里证明
\[
 \tag{9}
 M(N)=\mathfrak S(N)N+O(N L^{-1/30}).
\]
核心技术点是不能把每条等差数列的 GRH 误差直接累加到 \(\sqrt N\)，也不能把临界带中的每个除数项直接取绝对值。

### 4.1 远离平方根的部分

令 \(D_0=\sqrt N/L^{20}\)。先取 \(d\le D_0\)。若 \((d,N)>1\)，真素数 \(p=N-dm\) 必整除 \(N\)。该类项总贡献为 \(N^{o(1)}\)，可按 \(p\mid N\) 枚举，再用 \(\tau(N-p)\ll_\epsilon N^\epsilon\)。对其余 \(d\)，用 (6) 分部求和。权重 \(\log((N-p)/d^2)\) 在 \(0\le p\le N-d^2\) 单调，总变差至多 \(L\)。得到
\[
 \frac12\sum_{\substack{d\le D_0\\(d,N)=1}}
 \frac{\mu(d)}{\phi(d)}
 \{N(\log(N/d^2)-1)+d^2\}
 +O(D_0\sqrt N L^6+N^{o(1)}).
\]
花括号来自直接积分。由 \(d/\phi(d)\ll\log(2d)\)，最后的 \(d^2\) 项为 \(O(D_0^2 L)\)。

设
\[
 F_N(s)=\sum_{(d,N)=1}\frac{\mu(d)}{\phi(d)d^s}
 =\zeta(1+s)^{-1}
 \prod_{p\mid N}(1-p^{-1-s})^{-1}
 \prod_{p\nmid N}\frac{1-p^{-s}/(p-1)}{1-p^{-1-s}} .
\]
在 \(\Re s\ge-1/4\) 上，后面两乘积的狄利克雷系数绝对值乘 \(n^{1/4}\) 后求和为 \(O_\epsilon(N^\epsilon)\)。第一组素数的局部绝对值和为 \((1-p^{-3/4})^{-1}\)，第二组为 \(1+O(p^{-7/4})\)。这是因为一次项的差是 \(1/(p(p-1))\)，以后每次再除以 \(p\)。由 (7) 及部分求和，\(\sum_{d>t}\mu(d)/d=O(t^{-1/3})\)，含一个 \(\log d\) 的尾和亦然。把两乘积同 \(\mu(d)/d\) 卷积，得到 \(F_N(0)\) 与 \(F_N'(0)\) 截到 \(D_0\) 的误差为 \(O_\epsilon(N^\epsilon D_0^{-1/4}\log(2D_0))\)。具体地，先对卷积的另一因子 \(a\le D_0\) 用 \((D_0/a)^{-1/3}\)，再对 \(a>D_0\) 用加权绝对值和；对数损失可用把指数 \(1/4\) 略增来吸收。

由于 \(\zeta(1+s)^{-1}=s+O(s^2)\)，有
\[
 F_N(0)=0,\qquad F_N'(0)=\mathfrak S(N).
\]
于是短因子部分给出 \(\mathfrak S(N)N+O(N/L^{10})\)。

### 4.2 临界带的两个估计

固定 \(C>0\)，令 \(I\) 为
\([\,\sqrt N/L^C,\sqrt N L^C\,]\) 内的任意区间。定义
\[
 A_I(n)=\sum_{\substack{d\mid n\\d\in I}}\mu(d),
 \qquad
 \delta=1-\eta+\eta\log\eta,\qquad \eta=1/\log 2 .
\]
有 \(\delta=0.08607\ldots\)。以下所有估计对 \(I\) 一致，\(\ell^{O(1)}\) 的常数可依赖于 \(C\)。

\[
 \tag{10}
 \#\{1\le n<N:N-n\text{ 为素数},\ \exists d\mid n,\ d\in I\}
 \ll N L^{-1-\delta}\ell^{O(1)},
\]
\[
 \tag{11}
 \sum_{\substack{1\le n<N\\N-n\ {\rm prime}}}
 |A_I(n)|^2\ll N L^{-1}\ell^{O(1)}.
\]

(10) 利用具有中等大小除数的整数较稀疏，(11) 利用莫比乌斯系数之间的抵消。两者同时保持 \(N-n\) 为素数的条件。

**共用筛选。** 令 \(z=\exp(L/\ell^3)\)，\(\mathcal P=\{p:2<p\le z,\ p\nmid N\}\)，\(\nu=\sum_{p\in\mathcal P}1/p=\ell+O(\log\ell)\)。这里用到 \(\sum_{p\le z}1/p=\log\log z+O(1)\)，直接由 (6) 分部求和得到。对 \(a\le N^{O(1)}\)，\(\sum_{p\mid a}1/p=O(\log\ell)\)，按 \(p\le L\) 与 \(p>L\) 拆开即可。对 \(N-n\le z\) 的素数可直接付出 \(N^{o(1)}\)，即使用除数函数的固定次幂加权也一样。

令 \(J\) 为不小于 \(200\ell\) 的最小偶数。对局部量 \(0\le t_p\le1\)，\(\prod_{p\in\mathcal P}(1-t_p)\) 用包含排除展开到 \(J\) 项给出上界，可将 \(t_p\) 解释为独立事件的概率。下文中局部均值至多 \(3/p\)。若用局部均值形成乘积，截断尾部至多 \(\sum_{r>J}(3\nu)^r/r!\ll L^{-100}\)。用到的模数 \(b\) 均无平方因子，满足
\[
 b\mid\prod_{p\in\mathcal P}p,\quad\omega(b)\le J,\quad
 b\le z^J=N^{o(1)} .
\]
该族记为 \(\mathcal B\)。它的大小不超过 \(N^{o(1)}\)。所有出现的 CRT 计数误差因此能作幂次控制。

**证明 (10)。** 记 \(\omega_0(n)=\sum_{p\in\mathcal P}1_{p\mid n}\)，\(r=\lceil\eta\nu\rceil,\ k=\lfloor(\eta-1)\nu\rfloor\)。

若 \(\omega_0(n)\ge r\)，用
\(\binom{\omega_0(n)}k/\binom rk\)
作指示函数上界。选定 \(k\) 个整除 \(n\) 的素数，乘积记为 \(a\)。对 \(p\mid a\)，\(p\mid N-n\) 不可能。其余素数作上述筛选，按 \(a\mid n,b\mid N-n\) 计数，主项为 \(N/(ab)\)，误差至多 1。去掉 \(p\mid a\) 的筛选因子，损失至多 \(\ell^{O(1)}\)。因 \(a\le z^k=N^{o(1)}\)，得到
\[
 \ll N e^{-\nu}\ell^{O(1)}
 \frac{\nu^k}{k!\binom rk}+N^{o(1)}
 \ll N e^{-(1+\delta)\nu}\ell^{O(1)}.
\]
最后用 Stirling 公式，或对对数阶乘作积分估计。

若 \(\omega_0(n)<r\)，写 \(n=de,\ d\in I\)。按 \(d\) 的二倍区间 \([H,2H)\) 分组，用 \(1\le e\le N/H\) 的矩形上界计数。共 \(O_C(1+\ell)\) 个矩形。令 \(\gamma=\eta/2<1\)。每个待计的点均被
\[
 \gamma^{-\eta\nu}
 \prod_{p\in\mathcal P}
 \left(1-1_{de\equiv N\bmod p}
 -(1-\gamma)1_{p\mid de}\right)
\]
上界。两种同余事件互斥，局部被减项的均值为
\[
 \frac{p-1+(1-\gamma)(2p-1)}{p^2}
 =\frac{3-\eta}{p}+O(p^{-2}).
\]
用截断包含排除和 CRT，每个矩形主项至多
\[
 O\!\left(N\exp(-(3-\eta+\eta\log(\eta/2))\nu)\right).
\]
余项总计 \(N^{1/2+o(1)}\)，因为每个模数至多 \(b^2\) 个剩余类对，矩形两边均不超过 \(N^{1/2+o(1)}\)。由 \(\eta\log2=1\)，指数中的系数正是 \(1+\delta\)。合并两种情形即得 (10)。

**证明 (11)。** 先把非负的 \(|A_I(n)|^2\) 乘以
\(\sum_{b\in\mathcal B,\ b\mid N-n}\mu(b)\) 这个上筛权，再展开平方。写
\[
 d_1=gu,\quad d_2=gv,\quad(u,v)=1,\quad n=guvw.
\]
所得系数为
\(\mu^2(g)\mu(u)\mu(v)1_{(g,uv)=1}\)，另有限制 \(gu,gv\in I\) 及
\(guvw\equiv N\bmod b\)。因 \((b,N)=1\)，各个变量都与 \(b\) 互素。

先处理 \(u>N^{1/8}\)，以及 \(u\le N^{1/8},v>N^{1/8}\)。第一部分固定 \(b,g,v,w\)，令 \(U=N/(gvw)\)。则 \(u\) 落在不超过 \(U\) 的一个区间，受一个模 \(b\) 的单位类和 \((u,gv)=1\) 限制。用特征展开，互素条件并入诱导特征，由 (7) 其莫比乌斯和为 \(O_\epsilon(U^{1/2+\epsilon}(bgv)^\epsilon)\)。由于 \(U\ge N^{1/8}\)，将其界到 \(O(U N^{-1/16+O(\epsilon)})\) 后求和。这里 \(\sum_{gvw\le N}N/(gvw)\ll N(1+\log N)^3\)，而 \(|\mathcal B|=N^{o(1)}\)，所以仍有幂次节省。第二部分交换 \(u,v\)。

现在 \(u,v\le N^{1/8}\)。对 \(w\) 计数，给出
\[
 \frac{N}{bguv}\,1_{(b,guv)=1}+O(1).
\]
由 \(g\le\sqrt N L^C\)，总误差 \(\ll N^{3/4+o(1)}\)。

若 \(u,v\le L^{60}\)，主项先对 \(b\) 求和。由共用筛选，
\[
 \sum_{\substack{b\in\mathcal B\\(b,guv)=1}}\frac{\mu(b)}b
 \ll L^{-1}\ell^{O(1)} .
\]
此时 \(g\) 夹在 \(\sqrt N L^{-C-60}\) 与 \(\sqrt N L^C\) 之间，故 \(1/g,1/u,1/v\) 各自的求和至多 \(O_C(1+\ell)\)。

若 \(u>L^{60}\)，固定 \(b,g,v\)，先对 \(u\) 求和；另一侧 \(u\le L^{60},v>L^{60}\) 同理。由 (7) 和逐项去掉互素限制，
\[
 \left|\sum_{\substack{u\in I'\\(u,bgv)=1}}\frac{\mu(u)}u\right|
 \ll L^{-15} f(bgv),\qquad
 f(a)=\prod_{p\mid a}(1-p^{-3/4})^{-1},
\]
其中 \(I'\) 为 \(u>L^{60}\) 内的任意区间。具体地，将 \(\mu(u)1_{(u,a)=1}\) 写成 \(\mu\) 与所有素因子均整除 \(a\) 的整数指示函数的卷积，用 \(\sum_{t\le y}\mu(t)\ll y^{3/4}\)，再部分求和。由欧拉乘积或展开 \(f\)，\(\sum_{a\le N} f(a)/a\ll L\)，且 \(f(bgv)\le f(b)f(g)f(v)\)。主项的这一部分至多 \(O(N L^{-12})\)。这证明了 (11)。

### 4.3 过渡区收口

由 (10)、(11) 和 Cauchy，
\[
 \tag{12}
 \sum_{1\le n<N}\vartheta(N-n)|A_I(n)|
 \ll N L^{-\delta/2}\ell^{O(1)} .
\]

固定 \(n\) 时，
\[
 \sum_{\substack{d\mid n\\D_0<d<\sqrt n}}\mu(d)\log(n/d^2)
 =
 2\int_{D_0}^{\sqrt N}
 1_{t\le\sqrt n} A_{(D_0,t]}(n)\,\frac{dt}{t}.
\]
故 \(M\) 中临界带的贡献为 \(O(N L^{-\delta/2}\ell^{O(1)})\)。这里 \(\int dt/t=20\ell\)，并且 \(\delta/2>1/30\)。与第 4.1 节合并得到 (9)，从而完成 (1) 的证明。


## 5. 相关估计在几乎所有中心上的证明

这里不使用哥德巴赫的任何已知结论。事实上，下面的平均估计允许把 \(\vartheta\) 替换为任意有限的平方可和序列。

### 5.1 局部频率平方积分

记
\[
 L_I(t)=\sum_{m\in I}\mu(m)e(mt),\qquad I\subset[1,M].
\]
对任意两两不交的区间族 \(\mathcal I\)、任意特征 \(\chi\bmod q\)、任意 \(T\ge1\)，有
\[
 \tag{13}
 \sum_{I\in\mathcal I}\int_{-3T}^{3T}
 \left|\sum_{m\in I}\mu(m)\chi(m)e(zm/M)\right|^2 dz
 \ll_\epsilon MT(Mq)^\epsilon .
\]
导数版本（在和中乘 \(2\pi i m/M\)）也成立。

取 \(H=M/(10T)\)。对每个区间，在 \(|\xi|\le3T/M\) 上，长度 \(H\) 的矩形函数的傅里叶变换模长 \(\gg H\)。用实线上的 Plancherel，左边至多为常数倍
\[
 \frac M{H^2}\int_{\mathbb R}\sum_I
 \left|\sum_{m\in I\cap(x,x+H]}\mu(m)\chi(m)\right|^2dx.
\]
写 \(x=\theta+jH,\ 0\le\theta<H\)，固定 \(\theta\) 时所有 \(I,j\) 对应的区间两两不交。由 (8) 即得 (13)，包括 \(H<1\) 的情形。

还需要两种有理点版本。对模 \(q\) 全部剩余类，
\[
 \tag{14}
 \sum_{a\bmod q}\sum_I\int_{-3T}^{3T}
 |L_I(a/q+z/M)|^2\,dz\ll_\epsilon qMT(Mq)^\epsilon.
\]
先用加法正交性，按 \(g=(m,q)\) 分组，再在模 \(q/g\) 的单位群上用乘法特征正交性。相应的系数为 \(q/\phi(q/g)\)，内部对全部模 \(q/g\) 特征求和，\(m=gm'\)。若 \(g\) 含平方因子则项为零，其余情形
\(\mu(gm')=\mu(g)\mu(m')1_{(m',g)=1}\)。
额外互素条件并入模 \(q\) 的诱导特征即可。对每个特征应用 (13)，相应长度为 \(M/g\)，然后对 \(g\mid q\) 求和。导数同理。

对任意单个模 \(q\) 的乘法特征，也有
\[
 \tag{15}
 \sum_I\int_{-3T}^{3T}
 \left|\sum_{a\bmod q}^{*}\chi(a)L_I(a/q+z/M)\right|^2dz
 \ll_\epsilon qMT(Mq)^\epsilon.
\]
仍按 \(g=(m,q)\) 拆分。若 \(\chi\) 不经模 \(v=q/g\) 的单位群诱导，则 \(\sum_{a\bmod q}^*\chi(a)e(am/q)=0\)。否则该和等于
\[
 \frac{\phi(q)}{\phi(v)}\,\tau(\chi')\,\overline{\chi'}(m/g),
 \qquad \tau(\chi')=\sum_{a\bmod v}^{*}\chi'(a)e(a/v).
\]
对任意特征 \(|\tau(\chi')|\le\sqrt v\)，由对所有加法频率用 Parseval，再只保留单位频率可得。故总系数模长至多 \(\sqrt{qg}\)。由 (13) 对长度 \(M/g\) 的和应用估计，再用 Cauchy 吸收 \(q^{o(1)}\) 个因子分组。导数同理。

### 5.2 对步长族的统一估计

取 \(D\ge1,\ M=X/D,\ d\sim D\) 表示 \(D\le d<2D\)，其中 \(D\le\sqrt X\)。证明对每个 \(\alpha\in\mathbb R/\mathbb Z\) 和每个不交区间族，
\[
 \tag{16}
 \sum_{d\sim D}\sum_{I\in\mathcal I}
 |L_I(d\alpha)|^2\ll_\epsilon M\sqrt X\,X^\epsilon.
\]

由 Dirichlet 逼近取 \(\alpha=a/q+\beta,\ q\le\sqrt X,\ (a,q)=1,\ |\beta|\le 1/(q\lfloor\sqrt X\rfloor)\)。令 \(T=1+X|\beta|\)，则 \(qT\ll\sqrt X\)。按 \(s=da\bmod q\) 分组，点 \(z_d=Md\beta\) 在 \([-2T,2T]\) 内。固定 \(s\)，每个单位区间内的点数至多
\[
 O(1+D/(qT)).
\]
当 \(X|\beta|\le1\) 时直接数 \(d\)；其余情形用间距 \(Mq|\beta|\)。对每个点用
\(|F(y)|^2\ll\int_{y-1}^{y+1}(|F|^2+|F'|^2)\)
并求和。用 (14) 及其导数版本，得到
\[
 \sum_{d,I}|L_I(d\alpha)|^2
 \ll_\epsilon (1+D/(qT))qMT X^\epsilon
 =M(D+qT)O_\epsilon(X^\epsilon),
\]
这比 (16) 的右边更精确。

### 5.3 中心均方

令 \(P_X(\alpha)=\sum_{1\le p\le X}\vartheta(p)e(p\alpha)\)，则 \(\|P_X\|_2^2\ll X\log X\)。对 \(d\sim D\)，取 \([1,M]\) 的一层二进分割 \(\mathcal I\)。由 (16) 及 Parseval，
\[
 \sum_{h\in\mathbb Z}\sum_{d\sim D}\sum_{I\in\mathcal I}
 \left|\sum_{m\in I}\mu(m)\vartheta_X(h-dm)\right|^2
 \ll_\epsilon X^{3/2+\epsilon}M,
\]
其中 \(\vartheta_X\) 在 \([1,X]\) 外取零。对每个 \(h,d\) 单独选取最大区间，它可分解为每层至多两个完整二进格。对区间和用 Cauchy，再对 \(h,d\) 求和时可用每层所有格的平方和作上界。损失 \(O(\log^2(2X))\)。最后乘 \(2D\)，按 \(D\) 分层求和，由 \(DM=X\) 得 (2)。

该论证从头到尾没有使用任何一个中心存在真实素数配对。质数侧只用到 \(L^2\) 范数。GRH 的角色在于给出莫比乌斯特征和在不交区间上的变差控制。

## 6. 对每个中心均成立的频率部分

定义
\[
 \mathfrak A(U)=\bigcup_{\substack{1\le q\le U\\a\bmod q,\ (a,q)=1}}
 \{\alpha=a/q+u/X:\ |u|\le U/q\},\qquad 1\le U\le\sqrt X/3.
\]
这些弧在圆周上两两不交，因为不同约分分数相距至少 \(1/(qq')\)，且 \(U(q+q')/X<1\)。

令 \(V_{\mathfrak A}(h;X)\) 将 \(V(h)\) 中的每个尾段和换为
\[
 \int_{\mathfrak A(U)}P_X(\alpha)e(-h\alpha)L_{(y,h/d]}(d\alpha)\,d\alpha.
\]
最大值、模方及步长权 \(d\) 均照旧。则对每个 \(X/2<h\le X\)，
\[
 \tag{17}
 V_{\mathfrak A}(h;X)
 \ll_\epsilon X^{1+\epsilon}U(\sqrt X+U).
\]
特别地，任意固定 \(0<\rho<1/2\)，取 \(U=X^{1/2-\rho}\) 得到 \(O_{\rho}(X^{2-\rho/2})\)。这给出 (H) 的一个全中心、任意尾段的部分结果。弧的总测度只有 \(O(U^2/X)\)。这个估计不声称已覆盖大部分频率。

**证明。** 固定 \(q,u\) 和步长块 \(D\)，令 \(A_a=P_X(a/q+u/X)e(-h(a/q+u/X))\)，\(T=1+|u|\)。对不交区间族定义
\[
 F_{d,I}=\sum_{a\bmod q}^* A_a\,L_I(da/q+du/X).
\]
先证明
\[
 \tag{18}
 \sum_{d\sim D}\sum_I |F_{d,I}|^2
 \ll_\epsilon M(D+qT)X^\epsilon\sum_a^*|A_a|^2.
\]

写 \(g=(d,q),\ v=q/g,\ b=d/g\)。将 \(A_a\) 按 \(s=a\bmod v\) 合并为 \(A'_s\)，有 \(\sum_s|A'_s|^2\le g\sum_a|A_a|^2\)。固定单位类 \(b\bmod v\)，点 \(z_d=du/D\) 在单位区间内的重数至多 \(O(1+D/(qT))\)。同 (16)，用函数及导数的平方积分估计这些点的取值。

此时需要对所有单位类 \(b\bmod v\) 求和，函数为
\(\sum_{s\bmod v}^* A'_s L_I(bs/v+z/M)\)。
对乘法群用 Parseval，求和并积分后上界为
\[
 \sum_s |A'_s|^2\cdot
 \max_{\chi\bmod v}
 \sum_I\int_{-3T}^{3T}
 \left|\sum_s^*\chi(s)L_I(s/v+z/M)\right|^2 dz ,
\]
导数版本相同。由 (15) 及 \(gv=q\) 得到
\((1+D/(qT))qMT X^\epsilon\sum_a|A_a|^2\)，对 \(g\mid q\) 求和后即为 (18)。

将 (18) 用于每一层二进分割，取最大区间，乘步长权 \(d\le2D\)，再开平方。得到 \(O_\epsilon(X^\epsilon\sqrt{X(D+qT)}(\sum_a|A_a|^2)^{1/2})\)。现在用 Minkowski 对 \(q,u\) 求和积分。由 \(qT\le2U\)、弧不交和
\[
 \sum_{q\le U}\int_{|u|\le U/q}\frac{du}{X}
 \ll \frac{U\log(2U)}{X},
\]
一次 Cauchy 给出每个步长块的平方根上界
\(O_\epsilon(X^\epsilon\sqrt{U(D+U)}\|P_X\|_2)\)。按块平方求和即得 (17)。

若改用补集 \(\mathfrak m=\mathbb T\setminus\mathfrak A(U)\)，则
\(\sqrt{V(h)}\le\sqrt{V_{\mathfrak A}}+\sqrt{V_{\mathfrak m}}\)。
所以剩下的一个明确充分条件是对每个大偶数有
\(V_{\mathfrak m}(h;X)\le 40 h^2/\log^3 h\)，例如取 \(U=X^{0.49}\) 及最小的二次幂 \(X\ge h\)。把 \(P_X\) 换成 \(1_{\mathfrak m}P_X\) 代入第 5 节，还可直接证明这个条件的几乎处处版本。尚未证明它对每个中心都成立。


## 7. 影子检验

有两种等价的办法跟踪改权。第一种办法保持 (3) 的右边全部真实。于是它逐点等于 \(2\Lambda(n)\)，被删掉的素数和被添权的非素数幂合数都直接破坏这个逐点等式。即使 \(T_h\) 与狄利克雷卷积可交换，也不能在保持真实的 \(1,\log,\mu\) 的同时将左边换成 \(h\Lambda\)。

为看清相关估计本身在什么地方被击穿，还可以将改动传入 (3)。把左端素数权记为 \(U\)，把右端希望表示的权（含真素数幂修正）记为 \(F\)，\(F(1)=0\)。定义 \(b(1)=1\)，逐个 \(n\ge2\) 令
\[
 b(n)=1-\frac{2F(n)}{\log n}
 +\sum_{\substack{d\mid n\\1<d<n}}b(d)\frac{\log(n/d^2)}{\log n}.
\]
于是
\[
 2F(n)=\sum_{\substack{dm=n\\d<m}}(b(d)-b(m))\log(m/d).
\]
对真 \(\Lambda\)，唯一的解是 \(b=\mu\)。对改权后的 \(F\)，同一证明给出
\[
 \sum_{n<N}U(N-n)F(n)
 \ge M_{U,b}(N)-\tfrac12\sqrt{K(N)V_{U,b}(N)}
\]
只要 \(U\) 支撑在奇数上。\(M,V\) 分别用 \(U,b\) 代替 \(\vartheta,\mu\)。若左端是真权，偶素数已剔除。对单个 \(N\) 的底层消零权，若按照原有未加权配对和定义，则可以直接让 \(U,F\) 取那两个原权。要检验真 \(\log\) 权版本，须检验相应的加权和确实消零，不能从无权带符号和为零直接推出这一点。

* **完全积性删点和随机非负改权。** 若两端非负且支撑上没有任何配对，乘真实的对数仍然没有配对。取 \(U\) 为第一端权乘真对数，\(F\) 为第二端权乘真对数再加回高次幂。对于任务书中的有界权，左侧仅剩 \(O(\sqrt N L^3)\)。若改动仅在远端且短因子主项保持，则 \(V_{U,b}\) 必然超过 (H) 的阈值。若短端也受损，则须在 (9) 或 (H) 至少一处失败，不能宣称每一类影子都只在同一处失败。
* **保留全部真配对的带符号合数改权。** 若 \(F=\Lambda+u\)，\(u\) 支撑于 \((D,N)\)，\(D>\sqrt N\)，则递推保证 \(b(d)=\mu(d)\) 对 \(d\le\sqrt N\) 成立。若 \(D>N/2\)，在 \(D<n<N\) 上更有 \(b(n)=\mu(n)-2u(n)/\log n\)。固定左端真权时 \(M\) 完全不变，消零只能由大因子相关项造成。因而对相应的消零加权影子，(H) 和加权 (W) 阈值均被击穿。
* **原始带符号影子的无权约定。** 若 \(f=P+u\) 在非素数幂合数上改动，只有 \(\sum P(N-n)f(n)=0\)，记真实无权有序表示数为 \(r(N)\)。在原有合数支撑上，对 \(N-n\) 为奇素数的点，取
  \[
  F(n)=\Lambda(n)+\frac{L^2}{\log(N-n)}u(n).
  \]
  其他点仍取 \(\Lambda(n)\)，左端 \(U=\vartheta\)。这是明确把原影子的负总量转移到对数权的检验，并没有声称原影子的整除统计在重标度后仍精确相同。于是
  \[
   \sum_{n<N}\vartheta(N-n)F(n)
   =R(N)+Q(N)+L^2(-r(N)-u(N-2))
   \le Q(N)+L^2\|u\|_\infty.
  \]
  对 v3 的有界改权是 \(o(N)\)。短项保持不变，故相关估计必败。对涉及小合数的改权，或者 \(M_{U,b}\) 的主项失效，或者 \(V_{U,b}\) 超过阈值。若不转移原权，逐点的未加权 (3) 早已在每个改动点失效。

反射空间分类和行列式分解本身没有定义一对新的消零权，本证明没有调用它们。一个固定有限影子只测试相应尺度。对任意大尺度构造的消零族才检验渐近断言。

## 8. 还可以从假设中删去一段模数

在不损害正比例下界的前提下，可以将 (H) 的未知部分缩短。设
\[
 H_0=L^{1/100},\qquad
 D_1=\sqrt N\,e^{-H_0},\qquad Z_1=\sqrt N\,e^{H_0}.
\]
只需在 \(d\le D_1\) 上要求
\[
 \tag{H'}
 \sum_{d\le D_1}d\max_{Z_1\le y\le N/d}
 \left|\sum_{y<m\le N/d}\mu(m)\vartheta(N-dm)\right|^2
 \le 48N^2/L^3.
\]
这段缩减对充分大 \(N\) 超过任意固定对数幂。它没有声称单独证明所有被删去的模数的绝对均方和很小。

证明从未配对的除数式
\(2\Lambda(n)=\sum_{m\mid n}\mu(m)\log(n/m^2)\)
直接分成三段。

* \(m\le D_1\)。与第 4.1 节相同，只是积分上限改为 \(N\)，从 \(n=1\) 开始。补上 \((0,1)\) 所产生的积分误差，在除以 \(\phi(m)\) 后求和为 \(O(L^3)\)。各项权重总变差 \(O(L)\)。所得贡献在除以 2 后是 \(\mathfrak S(N)N+O(N/L^{10})\)。
* \(D_1<m\le Z_1\)。第 4.2 节对这段内任意固定子区间仍然给出 (10)、(11)，右端各多一个因子 \(O(1+H_0)\)。在 (10) 中只增加了覆盖 \(m\) 的二倍区间数，在 (11) 中只有 \(u,v\le L^{60}\) 时对 \(g\) 的调和求和长度增加。其他用到 \(N^{o(1)}\) 的地方仍成立。故 (12) 的右端也只多一个 \(O(1+H_0)\)。对 \(n<N/L^{10}\)，用 \(\sum_{n\le t}\tau(n)\ll t\log(2t)\) 直接估计。对剩余 \(n\)，写
  \(\log(n/m^2)=\log(n/N)-2\log(m/\sqrt N)\)。
  第一项大小至多 \(10\ell\)，对第二项按固定 \(m\) 区间作部分求和，变差 \(O(H_0)\)。带上 \(\vartheta(N-n)\)，总误差为
  \(O(N L^{-\delta/2}(1+H_0)^2\ell^{O(1)}+N/L^7)=O(N/L^{1/50})\)。
* \(m>Z_1\)。这时 \(d=n/m<D_1\)。\(\log(m/d)>0\)，在 \(m\) 上递增，最大不超过 \(\log(N/d^2)\)。分部求和后直接用 (H')，代价至多 \((1+o(1))N\)，这里已计入除以 2。

所以 (H') 同样推出 \(R(N)\ge(\mathfrak S(N)-1-o(1))N\)。它本身受 (2) 控制，第 6 节也允许这种区间截断。三个区间是原始因子和的不同部分，不能将本节误读为从 (H') 推出了完整的 (H)。

## 9. 利用 \(N\) 的局部因子调整阈值

不必对所有中心使用相同的常数 48。对 \((d,N)>1\) 的 \(B_d\) 项，出现的素数 \(N-dm\) 必为 \(N\) 的因子。和第 4.1 节一样，总损失为 \(N^{o(1)}\)。故 (1) 的 \(K(N)\) 可以换成
\[
 K_*(N)=\sum_{\substack{d\le\sqrt N\\(d,N)=1}}
 \frac{\log^2(N/d^2)}d
 =\frac{\phi(N)}{6N}L^3+O(L^2\ell^{O(1)}).
\]
具体地，对互素条件作包含排除，令 \(d=rs,\ r\mid N\)。对 \(s\) 作积分比较得到
\((L-2\log r)_+^3/6+O(L^2)\)。
再用 \(\sum_{r\mid N}\mu^2(r)(1+\log r)/r\ll\ell^{O(1)}\)，这由展开欧拉乘积并在 \(p=L\) 处划分即可证明。由同样的估计 \(N/\phi(N)\ll\ell^{O(1)}\)，误差相对趋零。

于是还有一个相对于奇异级数的充分条件
\[
 \tag{HN}
 Z(N):=\frac{\phi(N)V(N)\log^3N}{\mathfrak S(N)^2N^3}\le18 .
\]
它推出
\(R(N)\ge (1-\sqrt3/2-o(1))\mathfrak S(N)N\)。
系数 \(18=24\cdot(3/4)\) 来自给平方根项保留固定正余量。理论上任何固定小于 24 的常数都足够。

由于偶数 \(N\) 有 \(N/\phi(N)\ge2\)，且
\(\prod_{p>2}(1-(p-1)^{-2})\ge\prod_{j\ge1}(1-(2j)^{-2})=2/\pi\)，
(HN) 的阈值相对于 (H) 更宽。也可不用 Wallis 乘积，直接显式保留前两个偶数分母并对后续用积分上界得到严格比较。第 5、6 节关于 \(V\) 的部分定理仍然适用。此条件的作用是区分含有许多小素因子的中心与其他中心。下界证明本身不需要根据有限数据拟合参数。
