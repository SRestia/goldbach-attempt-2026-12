# Möbius 扭曲的素数分布估计

**结论为未闭合。** 下文的各估计都逐个应用于偶数 \(N\)，没有在 \(N\) 上取平均。目前的断点是第 4 节的式 (B)。第 5、6 节是独立的部分结果。

## 1. 目标及方法

设 \(L=\log N\)，\(Q=N^\beta\)，\(1/2<\beta<1\) 固定。对数均取自然对数。记

\[
 S_q(f)=\sum_{1\le n<N,\ q\mid N-n} f(n)\mu(N-n),\qquad
 \mathcal T(f)=\sum_{2\le q\le Q,(q,N)=1}\log q\,|S_q(f)|.
\]

待证 \(T=\mathcal T(\Lambda)=o(N)\)。可把上界问题对偶化为对任意 \(|a_q|\le 1\) 一致地估计加权和。以下只采用题设允许的 Dirichlet GRH（含 RH）。常数可依赖固定参数。写 \(N^{o(1)}\) 表示对任意固定 \(\varepsilon>0\) 可用 \(O_\varepsilon(N^\varepsilon)\) 控制。

### 1.1 复分析准备（已证，使用 GRH）

对模数 \(m\le N^{O(1)}\) 的任意 Dirichlet 特征 \(\chi\)，固定 \(\rho>0\)，在 \(\sigma\ge 1/2+\rho, |t|\le N^{O(1)}\) 上有

\[
 |1/L(\sigma+it,\chi)|\le N^{o(1)}.
\]

这里的 \(L(s,\chi)\) 表示 Dirichlet 函数。可假定 \(0<\rho<1/4\)。非主特征用 \(G=L(s,\chi)\)，主特征用 \(G=(s-1)L(s,\chi)/(s+1)\)。在以 \(2+it\) 为中心、半径 \(3/2-\rho/4\) 的盘中，GRH 使 \(G\) 解析无零，且 \(|G|\le N^{O(1)}\)。多项式界对非主特征由整周期和为零及分部求和得到，对主特征由
\(\zeta(s)=s/(s-1)-s\int_1^\infty\{x\}x^{-1-s}\,dx\)
和缺失的有限欧拉因子得到。取在圆心由欧拉积及主特征修正因子指定的对数，在半径 \(1/4\) 内有界。由 Borel–Carathéodory 不等式，在半径 \(3/2-\rho/2\) 内对数为 \(O_\rho(\log N)\)，再由三圆定理，半径 \(3/2-\rho\) 内为 \(O_\rho((\log N)^c)\)，其中 \(c<1\)。更靠右处用绝对收敛。去除主特征的修正因子即得所需上界。额外限制 \( (v,w)=1\) 时，各缺失因子之积的模至多
\(\prod_{p\mid w}(1-p^{-1/2})^{-1}\le N^{o(1)}\)
（\(w\le N^{O(1)}\)，对大素数逐个用 \(p^\varepsilon\) 控制）。

用截断 Perron 公式得到

\[
 \sum_{v\le Y}\mu(v)\chi(v)1_{(v,w)=1}\ll_\varepsilon N^\varepsilon\sqrt Y,\quad 1\le Y\le N.
\]

具体地，对 \(Y'=\lfloor Y\rfloor+1/2\)，先在 \(c=1+1/L\) 上积分到高度 \(N^6\)。单项截断误差为
\(O((Y'/v)^c/(N^6|\log(Y'/v)|))\)，这是对阶跃函数的 Fourier 反演尾积分分部所得。半整数使分母里的对数至少为 \(\gg 1/N\)，故总误差 \(O(N^{-3})\)。移至 \(1/2+\rho\)，水平边由上界可忽略，竖边损失 \(O(L)\)，取足够小的 \(\rho\) 即可。下文也在移线后保留这个积分。

## 2. 任意模数符号的短除数估计（已证，使用 GRH）

若 \(R\le N\)，\(|a_q|\le 1\)，\(0\le Y_q\le N-1\) 为各自选取的整数，则

\[
 \sum_{r\le R}\left|
 \sum_{\substack{q\le Q,(q,N)=1\\qd\le Y_q,\ qd\equiv N\bmod r}}
 a_q\mu(qd)\right|
 \ll_\varepsilon N^{1/2+\varepsilon}(R+\sqrt Q). \tag{I}
\]

**2.1 特征均值。** 对 \(|b_u|\le1,\ u\sim U\)（即 \(U\le u<2U\)），有

\[
 \sum_{m\le M}\frac1{\varphi(m)}
 \sum_{\chi\bmod m}\left|\sum_{u\sim U}b_u\chi(u)\right|
 \ll N^{o(1)}\sqrt U\,(M+\sqrt U),\qquad M,U\le N.
\]

令 \(F(x)=\sum b_u e^{2\pi iux}\)，由本原特征的 Gauss 和公式及字符正交，
\[
 \frac{k}{\varphi(k)}\sum_{\chi\bmod k}^{*}
 \left|\sum b_u\chi(u)\right|^2
 \le\sum_{a\bmod k,(a,k)=1}|F(a/k)|^2 .
\]
对本原特征，其有限 Fourier 和在单位频率由换元得到，在非单位频率为零（否则特征在向真因子模的约化核上恒为一）。由 Parseval 得 Gauss 和模为 \(\sqrt k\)。模一单独按恒等特征处理。对 \(k\sim K\) 全体既约分数的圆周间距至少为 \(1/(4K^2)\)。在各点取长 \(1/(8K^2)\) 的不交小区间，用 \(|F|^2\) 的区间平均及 \(\int|(|F|^2)'|\) 控制点值，求和再用 Parseval 和 Cauchy 得
\[
 \sum_{k\sim K}\sum_{a\bmod k,(a,k)=1}|F(a/k)|^2
 \ll(K^2+U)\sum|b_u|^2.
\]
一般特征由某本原 \(\chi^*\bmod k\) 诱导，写 \(m=kl\)，内和以 \(b_u1_{(u,l)=1}\) 为系数。固定 \(l\)，对 \(k\sim K\) 用 \(1/\varphi(kl)\ll N^{o(1)}/(Kl)\) 和 Cauchy（至多 \(O(K^2)\) 个特征），得 \(N^{o(1)}(K+\sqrt U)\sqrt U/l\)。分段并求和即证。

**2.2 公因子与尖截断。** 固定 \(r\) 写 \(g=(r,N),m=r/g\)。因 \((q,N)=1\)，必有 \(g\mid d\)，写 \(d=gd'\)，且 \((m,N/g)=1\)。保留平方自由 \(q,g\)，把
\(\mu(qd)=\mu(q)\mu(g)\mu(d')1_{(d',g)=1}1_{(d',q)=1}\)
的最后一个条件按 \(\sum_{h\mid(d',q)}\mu(h)\) 展开。写 \(q=hu,d'=hv\)，则 \((h,g)=1\)，
\[
 h^2uv\equiv N/g\bmod m,\qquad
 v\le Y_{hu}/(gh^2u).
\]
无解项删去，故 \((h,m)=1\)，\(u,v\) 取模 \(m\) 单位类。因 \(\mu(hv)=\mu(h)\mu(v)1_{(h,v)=1}\)，除 \(\mu(v)1_{(v,hg)=1}\) 外的系数仅与 \(g,h,u\) 有关且模不超过一。

固定 \(g,h\)，对 \(u\sim U\le Q/h\) 用字符正交。第 1.1 节的 Perron 积分可用 \(X_u=(Y_{hu}+1/2)/(gh^2u)\) 直接代入，删去 \(X_u<1\) 的项。因 \(Y_{hu}+1/2\) 与整数 \(gh^2uv\) 相距至少 \(1/2\)，有 \(|\log(X_u/v)|\gg 1/N\)，统一截断无碍。移线后对每个 \(s=1/2+\rho+it\)，抽出 \((N/(gh^2U))^{1/2+\rho}\)，余下的 \(u\) 系数模至多为一，且不依赖于 \(m\) 或 \(\chi\)。当 \((u,m)>1\) 时特征自动取零，不必把这条限制加入系数。特征的模一常数由同余右端给出，取绝对值后消失。对 \(m\le R/g\) 用 2.1 节，积分因子损失 \(O(L)\)，该块贡献至多
\[
 N^{O(\rho)+o(1)}
 \frac{\sqrt N}{h\sqrt g}\left(\frac Rg+\sqrt{Q/h}\right).
\]
水平边和截断累计可忽略（每个 \(r,q,h\) 的误差 \(O(N^{-3})\)，总数至多 \(N^{2+o(1)}\)）。对 \(g\mid N,h\le Q\) 及 \(U\) 的二进段求和，再取足够小的 \(\rho\)，即得 (I)。这里反复使用 \(\tau(n)=n^{o(1)}\)，可由对大素数有 \(j+1\le p^{\varepsilon j}\) 及有限小素数的单独常数推出。

**2.3 应用。** 若 \(F(n)=\sum_{r\mid n,r\le R} b_r\)，\(\max |b_r|\le N^{o(1)}\)，则
\[
 \mathcal T(F),\ \mathcal T(F\log)
 \ll_\varepsilon N^{1/2+\varepsilon}(R+\sqrt Q). \tag{II}
\]
将 \(n=N-qd\) 代入，外层绝对值用对偶符号实现，再交换 \(q,r\) 的和。因 \(n\) 的任意区间等于两段 \(qd\) 的初始区间之差，\(\log n\) 可用分部求和处理。外层 \(\log q\) 及分部求和均只损失对数。特别地，只要 \(R\le N^{1/2-\kappa}\) 且固定 \(\kappa>0,\beta<1\)，就有幂次节省。

## 3. 短除数筛及精确余项（已证，使用 GRH）

任选固定 \(0<\delta<1/6\)。设
\[
 D=N^{1/2-\delta},\quad J=\left\lceil 1000\,\frac{\log\log N}{\log\log\log N}\right\rceil,\quad
 z=N^{\delta/(4J)},\quad
 H_D(n)=\sum_{a\mid n,\ a\le D}\mu(a),\quad R_z(n)=1_{P^-(n)>z}.
\]
\(P^-,P^+\) 指最小、最大素因子，\(R_z(1)=1\)。

**3.1 筛的截断。** 以 \(z^{2^{-j-1}}<p\le z^{2^{-j}}\) 分组，直到上端小于 2。每组 \(\sum 1/p\) 有绝对常数上界，由第 5 节的素数分布估计分部求和即得。把每组的容斥截到至多 \(J\) 个不同素因子后相乘，得到 \(\widetilde R_z\)，展开的除数不超过 \(z^{2J}=N^{\delta/2}\)，各系数模不超过一。在某组有多于 \(J\) 个不同素因子的整数总数不超过
\[
 O(\log\log N)\,N\,C^{J+1}/(J+1)!\ \le N L^{-1000+o(1)}.
\]
只在这些整数上可能截错，且 \(|\widetilde R_z(n)|\le\tau(n)\)。

以下对任意集合 \(E\subset[1,N)\) 使用
\[
 L^2\sum_{n\in E}\tau(n)^2\tau(N-n)
 \ll L^{70}\sqrt{N|E|}.
\]
两次 Cauchy 给出此界，因为 \(\sum_{n\le N}\tau(n)^k\le N(1+L)^{2^k-1}\)。后式可由 \(\tau(n)^k\le\tau_{2^k}(n)\) 逐个素幂比较，再逐个因子求调和和得到。素幂比较也可把 \(k\) 个除数的指数按逐层非空子集编码为 \(2^k\) 个非负整数之和（包括空集以补足层数）。

乘积 \(H_D\widetilde R_z\) 按最小公倍数收集为 (II) 的权，系数模至多 \(\tau(r)^2\)，支持至多 \(DN^{\delta/2}=N^{1/2-\delta/2}\)。由 (II) 及截错集合界，
\[
 \mathcal T(R_z H_D\log)\ll N L^{-10}. \tag{III}
\]

**3.2 将素数一侧消去。** 设 \(\mathcal C\) 为满足下列条件的 \(n\)：
\[
 N/L^{400}< n<N,\qquad n\ \text{为平方自由合数},\qquad
 z<P^-(n)\le P^+(n)\le N/D.
\]
此处以后的 \(N\) 充分大，因而 \(N/L^{400}>N/D>D>z\)。对这个长度范围内的素数 \(n\)，有 \(R_zH_D(n)=1\)。若 \(n\) 有素因子 \(p>N/D\)，则 \(n=pt,\ t<D\)，\(p>D\)。于是 \(H_D(n)=\sum_{a\mid t}\mu(a)=1_{t=1}\)。若 \(n\) 是合数且有素因子不超过 \(z\)，则 \(R_z(n)=0\)。可删去的数包括：
- \(n\le N/L^{400}\)，由上面的集合界处理。
- 真素数幂，至多 \(O(\sqrt N L)\) 个。
- 有 \(p^2\mid n,\ p>z\) 的数，至多 \(O(N/z)\) 个，且 \(z\) 超过 \(L\) 的任意固定次幂。

故对任意模数子集 \(\mathcal D\subseteq[2,Q]\)（仍限 \((q,N)=1\)），用下标限制模数，有
\[
 \left|\mathcal T_{\mathcal D}(\Lambda)-
 \mathcal T_{\mathcal D}(1_{\mathcal C}H_D\log)\right|\ll NL^{-10}. \tag{IV}
\]
具体符号为 \(S_q(\Lambda)+S_q(1_{\mathcal C}H_D\log)=S_q(R_zH_D\log)\) 加上上述例外项。应用反三角不等式即得 (IV)。这里的例外只涉及内变量，不删去任何 \(N\)。

## 4. 等价的均衡相关和（断点）

对 \(n\in\mathcal C\) 取 \(p=P^-(n)\)。把含 \(p\) 与不含 \(p\) 的除数配对，
\[
 H_D(n)=\sum_{\substack{ab=n/p\\a\le D<pa}}\mu(a).
\]
若 \(a=1\)，则 \(p>D,\ p\le\sqrt n\)。若 \(a>1\)，有 \(p<a\)。当 \(a\ge N^{1/3}\) 取 \(u=a,v=pb\)，其余取 \(u=pa,v=b\)。于是
\[
 N^{1/3}\le u\le N^{2/3},\qquad
 N^{1/3}L^{-400}<v<N^{2/3}.
\]
\(p\le N^\gamma\) 且 \(0<\gamma<1/6-\delta\) 时必属第一种分组，\(N^{1/2-\delta-\gamma}<u\le N^{1/2-\delta}\)。其余部分至多有 \(1/\gamma\) 个素因子。

取 \(X=1\) 已可由 (IV) 确定精确断点。借第 6 节还可取 \(X=N^{\xi/\log\log\log N}\)，其中 \(\xi=\xi(\beta)>0\) 足够小。需要对某个固定 \(\beta>1/2\)（小于一）证明每个充分大的偶数 \(N\) 均满足
\[
 \boxed{
 \sum_{\substack{X<q\le N^\beta\\(q,N)=1}}
 \log q\left|
 \sum_{\substack{pab\in\mathcal C,\ p=P^-(pab)\\
 a\le D<pa,\ pab\equiv N\bmod q}}
 \mu(a)\log(pab)\,\mu(N-pab)\right|=o(N).
 }\tag{B}
\]
这里 \(X=1\) 或 \(X=N^{\xi/\log\log\log N}\) 任取其一即可。严格不等号保留了所有切点。未得到 (B) 所需的消去。由 (IV)，这里的误差规模和原目标相同。第 7 节给出量级比较。

## 5. 倍数和及一个对偶方向（已证，使用 GRH）

**5.1 基础输入及出处。** 对 \(0\le x\le N,\ m\le N,\ (a,m)=1\) 有
\[
 \sum_{n\le x,\ n\equiv a\bmod m}\Lambda(n)=x/\varphi(m)+O_\varepsilon(N^{1/2+\varepsilon}).
\]
自证方式与第 1.1 节相同。稍微放大圆盘后用 Cauchy 导数公式，得到
\(-L'/L(s,\chi)-1_{\chi\ \mathrm{主}}/(s-1)=O_\rho(\log N)\)
于同一范围。对 \(-L'/L\) 用相同 Perron 移线，主特征经过极点 \(1\) 产生 \(\lfloor x\rfloor+1/2\)，其余无极点。截断时 \(\sum\Lambda(n)n^{-1-1/L}\ll L^2\) 已够。最后对特征作正交平均。外部核对见 [Ernvall-Hytönen–Palojärvi 定理 3，第 2–3 页](https://arxiv.org/pdf/2003.01925#page=2)，它对 \(m\ge3,\ x\ge2,\ (a,m)=1\) 假设模 \(m\) 及其各约数的 GRH，显式误差在这里的范围内为 \(O(\sqrt N\log^2 N)\)。自证也覆盖模 1 和 2。第 1.1 节在模一给出的 \(M(t)=\sum_{d\le t}\mu(d)\ll_\varepsilon t^{1/2+\varepsilon}\) 可另核对 [Soundararajan 首页式 (1)](https://arxiv.org/pdf/0705.0723#page=1)。

写 \(U_q=\mu(q)S_q(\Lambda)\)，暂允许 \(q=1\)。若 \(q\) 含平方因子，\(S_q(\Lambda)=0\)，所以 \(|U_q|=|S_q(\Lambda)|\)。设
\[
 0\le\eta<\beta-\tfrac12,\quad H=N^\eta,\quad
 \Delta=\tfrac12\min(\beta-\tfrac12-\eta,1-\beta)>0,\quad
 F_h=\sum_{\substack{q\le Q,\ h\mid q\\(q,N)=1}}U_q.
\]
则
\[
 \sum_{h\le H}|F_h|\ll_\varepsilon N^{1-\Delta+\varepsilon}. \tag{V}
\]

**5.2 互补因子和移动端点。** 只需考虑 \(h\) 平方自由且 \((h,N)=1\)。令 \(k=N-n\)。若 \((k,N)>1,\Lambda(n)>0\)，则 \(n\) 是 \(N\) 的素因子幂，总共 \(O(L^2)\) 种，可在所有 \(h,q\) 加总时花 \(N^{o(1)}\) 排除或加回。令 \(j=0,1\)，约定 \((\log q)^0=1\)。对 \(h\mid k\)，有
\[
 \mu(k)\sum_{q\mid k,\ h\mid q}\mu(q)(\log q)^j
 =\mu^2(k)
 \begin{cases}
 1_{k=h}& j=0,\\
 \Lambda(k/h)+1_{k=h}\log h &j=1.
 \end{cases}
\]
这是把 \(q=k/d\) 后用 \(\mu*1\) 与 \(\mu*\log\) 的恒等式。记 \(B_{h,j}\) 为同一表达中仅保留 \(q>Q\) 并对 \(n<N\) 乘 \(\Lambda(n)\) 求和的量，暂不限制 \((q,N)\)。则
\[
 B_{h,j}=\sum_{n<N}\Lambda(n)\mu^2(k)
 \sum_{\substack{hd\mid k\\d<k/Q}}\mu(d)\log^j(k/d). \tag{VI}
\]
该式保留了 \(n<N-Qd\)。

**5.3 平方因子与主项。** 置 \(D_0=N/Q,\ A=N^{(\beta-1/2-\eta)/2}\)，把 \(\mu^2(k)=\sum_{b^2\mid k}\mu(b)\) 截到 \(b\le A\)。对所有 \(h\) 的误差绝对值之和至多 \(N^{o(1)}\sum_{b>A}N/b^2\)，因为每个 \(k\) 的 \((h,d)\) 重数至多 \(\tau(k)^2\)。在截断前先加入 \((h,d)=1\)。去掉 \((hdb,N)>1\) 的项只损失 \(N^{o(1)}\)。对剩余项按模 \([hd,b^2]\le H D_0 A^2=\sqrt N\) 用 5.1 及分部求和，合计误差至多
\(H D_0 A N^{1/2+o(1)}=N^{1+o(1)}/A\)。
把主项的 \(b\) 延至无穷的总误差仍为 \(O_\varepsilon(N^{1+\varepsilon}/A)\)。事实上，对 \(M=HD_0\) 使用
\[
 \sum_{v\le M}\frac{\tau(v)}{\varphi([v,b^2])}
 \ll_\varepsilon (Mb)^\varepsilon b^{-2}\tau(b^2)\log(2M),
\]
它来自 \([v,b^2]=vb^2/(v,b^2)\) 及按 \((v,b^2)\) 的约数求和，\(\varepsilon\) 可先缩小。

因此 \(B_{h,j}\) 的主项为
\[
 \int_Q^N \sum_{d<x/Q} c_{d,h}\log^j(x/d)\,dx,\qquad
 c_{d,h}=\mu(d)1_{(d,hN)=1}\sum_{(b,N)=1}\frac{\mu(b)}{\varphi([hd,b^2])}.
\]
令 \(K=Nh\)。绝对收敛区 \(\Re s>0\) 上，
\[
 \sum_d c_{d,h}d^{-s}=\frac1h\,\frac{G_K(s)}{\zeta(1+s)},\quad
 G_K(s)=\prod_{p\mid K}(1-p^{-1-s})^{-1}
 \prod_{p\nmid K}\left(1-\frac1{p(p-1)(1-p^{-1-s})}\right).
\]
对 \(p\mid h\) 的局部项是 \(1/(p-1)-1/(p(p-1))=1/p\)。对 \(p\nmid K\) 的局部项是 \(1-1/(p(p-1))-p^{-1-s}\)。

若 \(G_K(s)=\sum g(l)l^{-s}\)，则 \(\sum |g(l)|\sqrt l\ll_\varepsilon N^\varepsilon\)，由上式对不整除 \(K\) 的素数的绝对乘积以及第 1.1 节的有限积界得到。卷积 \(g*(\mu(d)/d)\) 并对 \(M(t)\) 分部求和，得对 \(Y\ge1\)
\[
 \left|\sum_{d\ge Y} c_{d,h}\right|
 +\left|\sum_{d\ge Y} c_{d,h}\log d\right|
 \ll_\varepsilon h^{-1}N^\varepsilon Y^{-1/2+\varepsilon}.
\]
具体地，内层尾从 \(Y/l\) 开始，界为 \(O_\varepsilon((Y/l)^{-1/2+\varepsilon})\)，\(l>Y\) 时用有界性。对数可先略缩小 \(\varepsilon\) 再吸收。由 \(s=0\) 处的值和导数得全和分别为 \(0,-G_K(0)/h\)。写
\[
 \mathfrak S(K)=G_K(0)=2\prod_{p>2}\left(1-\frac1{(p-1)^2}\right)
 \prod_{p\mid K,\ p>2}\frac{p-1}{p-2}
\]
（\(K\) 为偶数）。积分后，用 \(\sum_{h\le H}1/h\ll L\) 得
\[
 \sum_{\substack{h\le H,\ \mu^2(h)=1\\(h,N)=1}}
 \left|B_{h,j}-jN\mathfrak S(Nh)/h\right|
 \ll_\varepsilon N^{1-\Delta+\varepsilon}. \tag{VII}
\]
这里补足长度 \(Q\) 的误差为 \(O(QN^{o(1)})\)，尾积分为 \(O(N^{1+o(1)}D_0^{-1/2})\)。

**5.4 推论。** 全和减去大尾，\(j=0\) 时全和贡献至多 \(HL\)，得到 (V)。取 \(h=1,j=1\)，补去真素数幂给
\[
 \sum_{n<N}\Lambda(n)\Lambda(N-n)
 =N\mathfrak S(N)+\sum_{\substack{2\le q\le Q\\(q,N)=1}}\mu(q)\log q\,S_q(\Lambda)
 +O_\varepsilon\!\left(N^{1-\frac12\min(\beta-1/2,1-\beta)+\varepsilon}\right). \tag{VIII}
\]
于是目标要求逐偶数、绝对误差为 \(o(N)\) 的加权 Goldbach 渐近式。反向只控制一个对偶方向。另一方面，(VIII) 对两个固定指数相减，说明任意固定 \(1/2<\beta_0<\beta_1<1\) 之间的该有符号和有幂次节省。

**5.5 同时控制一族线性表示的必要条件。** 对 \(h\le H\) 平方自由且 \((h,N)=1\)，记
\[
 G_h=\sum_{n+hp=N,\ p\ \mathrm{素数},\ n\ge1}\Lambda(n)\log p,\qquad
 E_h=G_h-N\mathfrak S(Nh)/h .
\]
全和公式中 \(\mu^2(k)\) 删除 \(p\mid h\) 的项及真素数幂，留下的正是 \(p\nmid h\) 的素数。补回 \(p\mid h\) 和处理 \(k=h\) 对所有 \(h\) 合计至多 \(O(HL^3)\)。由 (VII)，对任意 \(0\le w_h\le1\)，如果
\(\sum_{h\mid q,\ h\le H}w_h\le C\) 对所有平方自由 \(q\le Q\) 成立，则
\[
 \sum_{\substack{h\le H,\ \mu^2(h)=1\\(h,N)=1}}w_h |E_h|
 \le C T+O_\varepsilon(N^{1-\Delta+\varepsilon}).
\]
可取 \(w_h=\prod_{p\mid h}(\log p/L)\)，因为除数和至多为 \(\prod_{p\mid q}(1+\log p/L)\le e\)。特别地，目标蕴含对每个 \(0<\alpha<\eta<\beta-1/2\) 的素数 \(h\in[N^\alpha,N^\eta]\)、\((h,N)=1\)，有 \(\sum_h|E_h|=o(N)\)。这里 \(N\) 仍逐个固定。这也是必要条件，不能从中逆推逐个模数的绝对值。

## 6. 小模数反演（已证，使用 GRH）

下文 \(\ell_2=\log\log N,\ \ell_3=\log\log\log N\)。固定 \(0<\eta<\beta-1/2\)。存在 \(\xi=\xi(\eta)>0\)，令 \(X=N^{\xi/\ell_3}\)，有
\[
 T_{q\le X}\ll_{\eta,\beta} T_{X<q\le Q}+O(NL^{-10}). \tag{IX}
\]
两侧均含原来的 \(\log q\) 和逐项绝对值。证明利用 (V) 以及下面的插值。

**6.1 多项式。** 对整数 \(n,d\ge1\) 可取次数 \(\le\min(n,C\sqrt{nd})\) 的实多项式 \(P_{n,d}\)，使 \(P(0)=1\)，对整数 \(1\le m\le n,\ 0\le l\le d\) 有
\[
 \binom{m+l}{l}|P(m)|\le e^{-3d}.
\]
若 \(d\ge n/2\) 用 \(\prod_{i=1}^n(1-m/i)\)。否则先取 \(\prod_{i=1}^d(1-m/i)\)，再对各 \(a=2^s d\le n/2,\ s=0,1,\ldots\) 乘
\[
 \frac{T_b((n+a-2m)/(n-a))}{T_b((n+a)/(n-a))},
 \qquad b=\left\lceil10d\sqrt{n/a}\right\rceil ,
\]
其中 \(T_b\) 为 Chebyshev 多项式。次数呈几何级数求和，若超过 \(n\)，可改用全零点方案。因
\(\operatorname{arcosh}((n+a)/(n-a))=2\operatorname{artanh}\sqrt{a/n}\ge 2\sqrt{a/n}\)，
每个 Chebyshev 比值在 \(0\le m\le n\) 上模至多一，\(m\ge a\) 时至多 \(2e^{-20d}\)。\(m\le d\) 的正整数处已有零点。若 \(m>d\)，令 \(t\) 为满足 \(a\le m\) 的因子个数，则 \(t\ge1,m/d\le2^{t+1}\)。首乘积和二项式的乘积之模至多 \((2e^2(m/d)^2)^d\)，故总界至多 \(e^{-3d}\)。作 Newton 展开 \(P(m)=\sum_i c_i\binom mi\)，有 \(|c_i|\le 2^i\)，由在 \(0,\ldots,i\) 的差分公式得到。

**6.2 分组。** 取 \(w_j=2^{-j}\)，\(J_0\) 为使 \(w_{J_0+1}\le\eta\ell_3/(200\ell_2)\) 的最小非负整数。令 \(j_0\) 为充分大的固定整数，\(P_0=N^{w_{J_0+1}}\)。把平方自由 \(r\le Q\) 的素因子分为
- 小于等于 \(P_0\) 的部分 \(r_s\)。
- 对 \(j_0\le j\le J_0\)，在 \((N^{w_j/2},N^{w_j}]\) 中的部分 \(r_j\)。
- 超过 \(N^{w_{j_0}}\) 的部分。

对 \(q\mid r,\ q\le X\) 同样分组，此时最后一部分必为一，因为 \(\ell_3\to\infty\)。令 \(l_j=\omega(q_j)\)，\(n_j=2/w_j\)，则 \(\omega(r_j)\le n_j\)。对任意 \(|f(q)|\le\log q\)，设
\[
 g(r)=\sum_{q\mid r,\ q\le X} f(q)
 \left(\sum_{\substack{m\mid r_s/q_s\\m\le N^{\eta/4}}}\mu(m)\right)
 \prod_{j=j_0}^{J_0} P_{n_j,l_j+j}\big(\omega(r_j/q_j)\big).
\]
当 \(m>d\) 时多项式值可非零，所以还需一次线性反演，才能确保所有小 \(r\) 上的插值精确。

以 \(g=\mathcal E f\) 表示以上线性映射，\(A\) 表示限制到 \(1\le r\le X\) 的方阵（只在平方自由、互素于 \(N\) 的指标上）。取 \(f(1)=0\)，在 \(r>1\) 用范数 \(\max |f(r)|/\log r\)。若 \(r_s\le N^{\eta/4}\)，小括号强制 \(q_s=r_s\)。此时每组 \(k=\omega(r_j)\) 对所有 \(q_j\mid r_j\) 的绝对系数和至多
\[
 1+\sum_{l=0}^{k-1}e^{-3(l+j)}
 \le 1+e^{-3j}/(1-e^{-3}).
\]
取 \(j_0\) 足够大使这些上界之积小于 \(3/2\)。对 \(r\le X\)，对角为一，故 \(\|A-I\|<1/2\)。用 \(\widetilde f=A^{-1}f\) 代替 \(f\) 构造 \(g=\mathcal E\widetilde f\)，即有 \(g=f\) 于小模数且 \(\|\widetilde f\|\le2\)。对任意 \(r_s\le N^{\eta/4}\) 得 \(|g(r)|\le3\log r\)。对其余 \(r\) 用粗界 \(|g(r)|\le 2L\,3^{\omega(r)}\)，这是按 \(q\mid r\) 及小括号里的 \(m\) 计数得到。

**6.3 支持与误差。** Newton 展开中 \(\binom{\omega(r_j/q_j)}i\) 恰好计数含 \(i\) 个素因子的 \(m_j\mid r_j/q_j\)。故 \(g(r)=\sum_{h\mid r} b_h\)，其中 \(h=qm\prod m_j\)，\(|b_h|\le2L\sum_{q\mid h}2^{\omega(h/q)}=2L3^{\omega(h)}\)。又
\[
 \frac{\log h}{L}\le
 \frac{\xi}{\ell_3}+\frac\eta4+
 C\sqrt2\left(\sqrt{(J_0+1)\sum_j w_j l_j}
              +\sum_{j\ge j_0}\sqrt{j w_j}\right).
\]
由 \(J_0+1=O(\ell_3)\)，\(\sum w_j l_j\le2\xi/\ell_3\)，先取 \(j_0\) 大再取 \(\xi\) 小，使右端 \(\le\eta\)。所以 \(\sum_{r\le Q,(r,N)=1}g(r)U_r=\sum_{h\le H}b_h F_h\) 有幂次节省。这里对非平方自由 \(r\) 可令 \(g\) 任意，因为 \(U_r=0\)。

对坏集取 \(v=\ell_3/(2\log P_0)\)。由 5.1 分部求和有 \(\sum_{p\le t}1/p=\log\log t+O(1)\) 及 \(\sum_{p\le t}(\log p)/p\ll\log t\)。用凸性得 \(\sum_{p\le P_0}(p^v-1)/p\ll P_0^v=\sqrt{\ell_2}\)。故
\[
 \sum_{\substack{r\le Q\\r_s>N^{\eta/4}}}\frac{\mu^2(r)3^{\omega(r)}}r
 \le N^{-\eta v/4}\prod_{p\le N}\left(1+3p^{-1+v1_{p\le P_0}}\right)
 \le L^{-25+3+o(1)}.
\]
由 \(|U_r|\le NL/r\)，坏集总贡献为 \(O(NL^{-10})\)。最后令 \(f(q)=\log q\,\operatorname{sgn}(U_q)\)，把 \(r>X\) 的项移到右边即得 (IX)。这一步没有将 \(N\) 的例外集引入原目标。

## 7. 差距及逐项估计的下界

**7.1 粗上界（已证）。** 对所有 \((q,N)=1,\ q\le Q\)，有
\(\sum_{p<N,\ p\equiv N\bmod q}\log p\ll_\beta N/\varphi(q)\)。这里给出一个自含的筛证明。置 \(Y=N/q,\ Z=Y^{1/8}\)，记 \(\mathcal A=\{d\le Z:(d,q)=1,\mu^2(d)=1\}\)，\(G=\sum_{d\in\mathcal A}1/\varphi(d)\)。取 \(y_l=\mu(l)/(\varphi(l)G)\) 于 \(\mathcal A\)，再定义 \(\lambda_d/d=\sum_{l\in\mathcal A,d\mid l}\mu(l/d)y_l\)。则 \(\lambda_1=1,\ |\lambda_d|\le d\)，
\[
 \sum_{d,e\in\mathcal A}\frac{\lambda_d\lambda_e}{[d,e]}
 =\sum_{l\in\mathcal A}\varphi(l)y_l^2=1/G.
\]
这是把 \((d,e)=\sum_{l\mid(d,e)}\varphi(l)\) 代入后用反演所得。对 \(p>Z\) 用 \((\sum_{d\mid p,d\in\mathcal A}\lambda_d)^2=1\)，扩展到整个等差数列后，素数个数上界为 \(Z+Y/G+O(Z^4)\)。对 \(n\le Z,(n,q)=1\) 按根基 \(\operatorname{rad}(n)\) 分组，得 \(G\ge\sum_{n\le Z,(n,q)=1}1/n\)。分离含 \(q\) 的素因子的部分，这个调和和至少为 \(\varphi(q)\log Z/q\)。又 \(\log Y\ge(1-\beta)L\)，所以上界成立。真素数幂对全部模数只贡献 \(N^{1/2+o(1)}\)。由
\(q/\varphi(q)=\sum_{d\mid q}\mu^2(d)/\varphi(d)\)
及 \(\sum1/(d\varphi(d))<\infty\)，得
\[
 \sum_{q\le Q,(q,N)=1}\log q\sum_{\substack{n<N\\q\mid N-n}}
 \Lambda(n)|\mu(N-n)|\ll_\beta NL^2.
\]
每个二进区间 \(M<q\le\min(2M,Q)\) 上求和，去掉外层对数时上界为 \(O_\beta(N)\)。在覆盖一段固定正指数区间的 \(\asymp L\) 个二进区间上，若能把无对数的段估计一致改善到 \(o(N/L^2)\)，这些段即可达标。原目标允许各段有强弱之分。

**7.2 逐项取模的代价（已证，使用 GRH）。** 取任意
\[
 F(n)=\sum_{\substack{r\mid n\\r\le\sqrt N}}\big(b_r+c_r\log n\big),\qquad
 |b_r|+|c_r|\le N^{o(1)}.
\]
设 \(\mathcal I=\{N^{1/16}<q\le N^{1/8},\ (q,N)=1,\ \mu^2(q)=1\}\)。则
\[
 \sum_{q\in\mathcal I}\log q\!\!\sum_{n<N,\ q\mid N-n}
 |\Lambda(n)-F(n)|\,|\mu(N-n)|
 \gg N L^2\,\frac{\varphi(N)}N . \tag{X}
\]
特别在 \(N=2^k\) 时损失至少达到 \(NL^2\) 的规模。这里比较的是把内层先取绝对值的做法，不给 \(T\) 同样的下界。

证明用模至多一的测试函数 \(-\mu(n)\) 乘差，取实部，且 \(|\mu(N-n)|=\mu^2(N-n)\)。先估计 \(F\) 部分。展开 \(\mu^2(N-n)\) 截在 \(b\le B=N^{1/16}\)。尾按 \(N-n\) 的约数重数控制为 \(N^{1+o(1)}/B\)。对固定 \(q,b,r\)，写 \(n=rv\)，\(rv\equiv N\bmod [q,b^2]\)。若有解，\(v\) 落于一个等差数列。若类不既约，则先从 \(v\) 抽出剩余类和模数的最大公因子，再用既约类特征正交。因 \(\mu(rv)\) 迫使所抽出因子与 \(r\) 互素且各自平方自由，余下的互素条件可作为第 1.1 节的 \(w\)。由该节及分部求和，总界为
\[
 N^{o(1)}N^{1/8}B\sum_{r\le\sqrt N}\sqrt{N/r}
 +N^{1+o(1)}/B\ll N^{15/16+o(1)} .
\]
这里若抽出的乘积已含平方因子，相应项直接为零。

另一方面 \(-\mu(n)\Lambda(n)\) 只留下带 \(\log p\) 的素数。用同样截断，对 \((qb,N)=1\) 的项按模 \([q,b^2]\) 应用 5.1，非互素项只有 \(p\mid N\) 的贡献。真素数幂、截断尾及主项延拓到无穷的合计误差为 \(O(N^{15/16+o(1)})\)，所用延拓界见 5.3，其中 \(v=q\)。素数部分等于
\[
 N\sum_{q\in\mathcal I}\frac{\log q}{q}
   \prod_{p\nmid qN}\left(1-\frac1{p(p-1)}\right)
 +O(N^{15/16+o(1)}).
\]
因 \(2\mid N\) 该乘积有绝对正常数下界。展开平方自由及互素指示函数得
\[
 \sum_{q\le x,(q,N)=1}\mu^2(q)
 =x\frac{\varphi(N)}N\prod_{p\nmid N}(1-p^{-2})+O(\sqrt x\,\tau(N)).
\]
对 \(\mathcal I\) 分部求和即得 (X)。故即使已控制所有短除数权，要消去合数余项仍须利用其内部符号。

## 8. 文献核对与有限核验

1. [Huang–Li，arXiv:2005.03811v2，第 4 页](https://arxiv.org/pdf/2005.03811#page=4) 已打开。原文的扭曲假设含全部既约类、所有前缀、减去总和除以 \(\varphi(q)\) 的中心项，并要求任意对数精度。本稿直接处理任务书单端点量，未使用这条假设。
2. [Moya，Zenodo 21939906](https://zenodo.org/records/21939906) 已打开记录页和摘要，未能打开所附 PDF。摘要指出 \(d>\alpha\) 换元后应保留 \(n<N-\alpha k\)。第 5 节独立推导移动端点，只对普通 \(\Lambda\) 等差数列和作分部求和。
3. [Aquila，Hexagon 2612.00985v1，Theorem A (J)](https://hexagonmath.org/pdf/2612.00985v1#page=1) 已打开，以下只比较量级。取辅助模数为一、符号为 \(\mu\)，该条件命题对任意由 \(k\le N^\theta\) 中平方自由且互素于 \(N\) 的数构成的子集 \(\mathcal D\) 给出
\[
 \sum_{k\in\mathcal D}\max_{0\le y<N}
 \left|\sum_{p\le y,\ k\mid N-p}\mu(N-p)\log p\right|
 \ll NL^{-c}\sum_{k\in\mathcal D}\frac1{\varphi(k)}+NL^{-A},
 \quad 0<\theta<1,\ A>0.
\]
其分支 II 允许 \(0<c<1/2\)，还列有仿射行列式论证等条件。没有把它当成 GRH 下的已证定理。即使按该形式计算，直接全段求和加权也只得 \(O(NL^{3/2+\varepsilon})\)。若同一形式能取 \(c>2\)，才可直接由这一路上界推出目标。并未声称这种更强条件是必要条件。
4. [Cantarini，arXiv:2607.09110v2](https://arxiv.org/pdf/2607.09110#page=1) 已打开。其摘要所涉显式公式对加法参数取带符号加权平均，还列出零点单性和负矩条件，未用作输入。

在工作目录内以 Python 内存计算核对了第 5 节的全和恒等式、移动端点及第 4 节最小素因子配对。对 \(1\le k\le1750\) 及所有 \(h\mid k\) 各试 \(Q=2,\lfloor k^{0.58}\rfloor,\lfloor k^{0.82}\rfloor,k,k-1\)，共 66,735 次移动端点核验。对 \(2\le n\le1750\) 的平方自由数及所有整数 \(1\le D\le n\) 做了 928,800 次配对核验。全部通过。有限核验只检查代数式及边界，不用于推断渐近估计。

**最终状态。** (I)–(X) 是在题设 GRH 下推导的部分结果。(B) 没有证明。本文不主张这些部分结果的文献优先权。
