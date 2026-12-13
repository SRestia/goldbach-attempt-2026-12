# 路线 D　反射 Möbius 扭曲的色散估计

读到两路回报后，另写了[真正的 Vaughan Type II 续稿](./route_D_typeII.md)。续稿保留独立截点并改用另一组分解参数，具体断点见续稿式 (25)。本稿式 (12) 是不同分解的相应断点。

**状态：未闭合。** 以下使用题面许可的 Dirichlet GRH。目标是每一个充分大的偶数。第 3 至 5 节给出逐点分段，第 6 节列出尚缺的估计，第 7 节给出有例外集的全和估计。所有分段和例外集结果都是本文推导，不主张首创。

## 1. 原命题、截点和平方模

写 \(L=\log N,\ e(t)=\exp(2\pi i t)\)，自然数从 1 开始。定义

\[
 f_N(n)=\Lambda(n)\mu(N-n),\quad F(y)=\sum_{n\le y}f_N(n),\quad
 T_q(y)=\sum_{\substack{n\le y\\ n\equiv N\bmod q}}f_N(n).
\]

[Huang–Li v2，第 4 页，定理 1 之前的定义及推论 1，第 5 页说明](https://arxiv.org/pdf/2005.03811#page=4) 的正式定义对所有 \(q\le N^\sigma\) 求和，每个模数再对 \(y<N\) 和 \((a,q)=1\) 取最大值，中心为 \(F(y)/\varphi(q)\)。第 5 页允许归约只用下式。要求存在固定 \(1/2<\sigma<1\)，对每个固定 \(A>0\) 和每个充分大的偶数 \(N\)，

\[
 D_\sigma(N)=\sum_{\substack{q\le N^\sigma\\(q,N)=1}}\max_{0\le y<N}
 \left|T_q(y)-F(y)/\varphi(q)\right|\ll_{A,\sigma} NL^{-A}. \tag{1}
\]

原推论 1 中常规 EH 的范围为 \(N^\theta L^{12+\varepsilon}\)，扭曲范围为 \(N^{1-\theta}\)。取 \(\theta=1-\sigma\)，常规一侧的幂指数严格低于 \(1/2\)。[Moya，Zenodo 预印本，式 (4.2)、(5.1)–(5.5) 及定理 5.2](https://zenodo.org/records/21939906) 的截断可以直接查算。令 \(m=N-n,\ k=m/d\)，则 \(d>\alpha\) 等价于 \(n<N-\alpha k\)。式 (5.4)–(5.5) 要求在 \(k<(N-1)/\alpha,\ (k,N)=1\) 上分别控制 \(\log(2k)|\Delta_0|\) 和 \(|\Delta_1|\) 之和到任意 \(NL^{-A}\)，其中 \(\Delta_j\) 用 \(f_N(n)\log^j(N-n)\) 在 \(n<N-\alpha k\) 的固定类偏差。取 \(\alpha=N^{1-\sigma}\) 时由 (1) 分部求和得到，每项至多损失 \(O(L)\)。严格上端点可取 \(\lceil N-\alpha k\rceil-1\)。

对任何固定 \(0<\sigma<1\)，在“任意 \(A\)”的量词下，(1) 等价于

\[
 E_\sigma(N)=\sum_{\substack{q\le N^\sigma\\(q,N)=1\\ \mu^2(q)=1}}
 \max_{0\le y<N}|T_q(y)|\ll_{A,\sigma}NL^{-A}. \tag{2}
\]

证明如下。令 \(t=\lceil3L\rceil\)。每个 \(\binom tj\) 整除 \(\operatorname{lcm}(1,\ldots,t)\)，因为对每个素数的每层整部差至多 1。因此
\[
 2^t/(t+1)\le\operatorname{lcm}(1,\ldots,t)\le t^{\sqrt t}\prod_{p\le t}p .
\]
故有素数 \(\ell\le t\) 不整除 \(N\)。取 \(q=\ell^2\)，同余类内 \(T_q=0\)，于是 \(\|F\|_\infty\ll L^2 D_\sigma\)。全部非平方自由模数也有 \(T_q=0\)。由 \(q/\varphi(q)=\sum_{d\mid q}\mu^2(d)/\varphi(d)\) 和 \(\prod_p(1+1/(p(p-1)))<\infty\) 得 \(\sum_{q\le N}1/\varphi(q)\ll L\)。所以 \(E_\sigma\ll L^3 D_\sigma,\ D_\sigma\ll L E_\sigma\)，后者用到 \(T_1=F\)。原中心化式中 \(q=1\) 项恒为零。

还有一个简化。Moya 式 (4.2) 中的非互素 \(k\) 只涉及 \(n=p^j,\ p\mid N\)，取绝对值合计 \(O(N^\sigma L^3)\) 即够。其余用 \(\mu^2(m)\mu(m/k)=\mu(m)\mu(k)\) 和单调权 \(\log(k/m)\) 分部求和，大因子项直接受 \(O(L E_\sigma)\) 控制。此处没有假定 (2) 已成立。

## 2. 解析输入和统一记号

下文 \(v\sim V\) 指 \(V\le v<2V\)，允许在端点截短。任意固定次幂的对数、固定次幂的除数函数均可吸收入 \(N^\varepsilon\) 或 \(X^\varepsilon\)。除数界由对大素数用 \(j+1\le 2^j\le p^{\varepsilon j}\)、小素数逐个吸收常数得到。\(N^{o(1)}\) 形式的界表示对每个固定 \(\varepsilon>0\) 付出 \(O_\varepsilon(N^\varepsilon)\)。

**引用。** [He–Huang，Acta Arith. 175 (2016)，第 204 页，引理 3.2](https://www.impan.pl/shop/en/publication/transaction/download/product/91740?download.pdf=#page=4) 取其无零区域参数为 0，在 GRH 下，对所有模 \(r\) 特征及 \(\Re s\ge1/2+\varepsilon\)，
\[
 |1/L(s,\chi)|\ll_\varepsilon (r(1+|\Im s|))^\varepsilon .
\]
这里 \(L(s,\chi)\) 表示 Dirichlet 函数。故 \(r,P,Y\le N^{O(1)},\ Y\ge1\) 时
\[
 \sup_{z\le Y}\left|\sum_{\substack{u\le z\\(u,P)=1}}\mu(u)\chi(u)\right|
 \ll_\varepsilon N^\varepsilon\sqrt Y . \tag{3}
\]
可将互素条件并入模 \(rP\) 的非本原特征。对 \(\lfloor z\rfloor+1/2\) 用截断 Perron，取起线 \(1+1/\log(2Y+2)\)，高度 \(T=(NY+2)^{10}\)。由截断核误差 \(\ll (x/n)^{\Re s}\min(1,(T|\log(x/n)|)^{-1})\) 求和得 \(O((Y+1)\log(2Y+2)/T)\)。移动至 \(1/2+\eta\)，竖线为 \(O(Y^{1/2+\eta}(rPT)^\eta\log T)\)，横线可忽略，按 \(\varepsilon\) 缩小 \(\eta\) 即得。唯一可能的主特征极点在取倒数后是零点。

**大筛的用法。** 频点间圆周距离至少 \(\delta\) 时，对支撑在长度 \(Z\) 的整数区间的系数有
\[
 \sum_j\left|\sum_u c_u e(u\alpha_j)\right|^2
 \ll (\delta^{-1}+Z)\sum_u|c_u|^2 .
\]
平移支撑起点，对每个频点取不交的长 \(\delta\) 区间，用模平方的积分均值加其导数绝对值积分，再用 Cauchy 和 Parseval 即得。对分母 \(r\le R\) 的既约分数取 \(\delta=R^{-2}\)，由本原 Gauss 和及正交得到
\[
 \sum_{r\le R}\frac r{\varphi(r)}
 \sum_{\chi\bmod r}^{*}\left|\sum_u c_u\chi(u)\right|^2
 \ll (R^2+Z)\sum_u|c_u|^2. \tag{4}
\]
具体地，本原特征有 \(\sum_{a\bmod r}\bar\chi(a)e(au/r)=\chi(u)\tau(\bar\chi)\)。非单位 \(u\) 时，对 \(p\mid(u,r)\) 取模 \(r/p\) 等于 1 且特征值非 1 的单位作换元。单位时直接换元。Parseval 给 \(|\tau|^2=r\)，再把特征平方和放大到全部特征。

**引用。** [Bettin–Chandee，Adv. Math. 328 (2018)，定理 1，式 (1.2)](https://arxiv.org/pdf/1502.00769#page=2) 只需其第三变量取 1 的情形。任意复系数支撑在两个二进区间，对非零整数 \(\vartheta\)，
\[
 \left|\sum_{\substack{m\sim M,n\sim J\\(m,n)=1}}a_m b_n e(\vartheta\bar m/n)\right|
 \ll_\varepsilon (MJ)^\varepsilon \|a\|_2\|b\|_2
 (1+|\vartheta|/(MJ))^{1/2}
 \left[(MJ)^{7/20}(M+J)^{1/4}+(MJ)^{3/8}(M+J)^{1/8}\right]. \tag{5}
\]
这里及下文横线表示相应模的逆元，复共轭会另行说明。区间与原文的上端点参数相差常数倍。式 (5) 允许乘子随 \(N\) 变化，必须保留其代价。

## 3. 逐点结果一　大筛处理短因子

令 \(P_I(n)=\sum_{d\mid n,\ d\in I}\mu(d)\log d\)。由 \(\log n=\sum_{d\mid n}\Lambda(d)\) 及 Möbius 反演，\(\Lambda(n)=-P_{[1,\infty)}(n)\)。去掉 \((n,N)>1\) 的代价在 (2) 中合计 \(N^{o(1)}\)，因为只涉及 \(p\mid N\) 的幂，且每个 \(n\) 至多计 \(\tau(N-n)\) 次。去掉后令 \(k=(N-n)/q\)，由 \(\mu(qk)=\mu(q)\mu(k)1_{(q,k)=1}\) 得

\[
 T_q(y)=-\mu(q)\sum_{\substack{1\le n=N-qk\le y\\(k,qN)=1}}
 \mu(k)P_{[1,\infty)}(n)+\text{上述误差}. \tag{6}
\]
这里 \(q\) 限制如 (2)，于是 \((n,N)=1\) 等价于 \((k,N)=1\)。每个被计的 \(d\) 都与 \(N\) 互素。先对真实 \(\Lambda\) 去掉非单位，然后再展开很重要。

**已证，GRH 下。** 对固定 \(0<\eta<1/2,\ 0<\sigma<1\)，把 (6) 右侧的 \(P\) 换成 \(P_{d\le D_0},\ D_0=N^{1/2-\eta}\)。其逐模最大绝对值之和至多
\[
 \ll_{\eta,\sigma,\varepsilon}
 N^{1-\min(\eta/2,(1-\sigma)/4)+\varepsilon}. \tag{7}
\]
甚至可用任意 \(N^{o(1)}\) 大小的 \(d\) 系数。以下证明中的截点和外部符号都可逐个 \(q\) 选择。

取 \(q\sim Q,\ K=N/Q\)。对偶化绝对值，取任意 \(|w_q|\le1\)，把 \(\mu(q)\) 吸收入权。展开 \(1_{(q,k)=1}=\sum_{g\mid(q,k)}\mu(g)\)，写 \(q=gu,k=gv\)，非零时 \(\mu(k)=\mu(g)\mu(v)1_{(v,g)=1}\)。令 \(U'=Q/g,V'=K/g\)，可只考虑 \(g\le\min(2Q,K)\)。条件成为 \(g^2uv\equiv N\bmod d\)。略去 \((g,d)>1\)，按模 \(d\) 的全部特征展开，系数模为 \(1/\varphi(d)\)。按导子 \(r\sim R\) 分组并写 \(d=rh\)，本原特征作用于 \(u,v\)，附加 \((uv,h)=1\)。对每个 \(h\)，有 \(1/\varphi(rh)\ll N^{o(1)}/(Rh)\)。

第一种估计对每个 \(u\) 和每个特征，直接对允许的 \(v\) 区间用 (3)，保留 \((v,gNh)=1\)。对 \(h\) 的调和和吸收后，每个 \(g,R\) 的代价为
\[
 N^{o(1)} R U'\sqrt{V'} .
\]
第二种估计把 \(v\) 的逐 \(q\) 区间约束展开成有限傅里叶级数。取周期 \(P>2V'+2\) 且 \(P\asymp V'+1\)，平衡频率 \(j\) 的系数为 \(O(1/(1+|j|))\)，系数可留在 \(u\) 权内。固定 \(h,j\)，对两边用 Cauchy 和 (4)，对 \(j,h\) 求和仅损失对数，得
\[
 N^{o(1)}\frac{\sqrt{U'V'(U'+R^2)(V'+R^2)}}R
 \ll N^{o(1)}\left(\frac{U'V'}R+U'\sqrt{V'}+V'\sqrt{U'}+R\sqrt{U'V'}\right).
\]
对 \(R\le(V')^{1/4}\) 用第一种，其余用第二种。对 \(g,R\) 求和得
\[
 N^{o(1)}(NK^{-1/4}+NQ^{-1/2}+D_0\sqrt N).
\]
若 \(Q\le N^\eta\)，全用第一种得到 \(N^{o(1)}D_0 Q\sqrt K\le N^{1-\eta/2+o(1)}\)。若 \(Q>N^\eta\)，用前一式。求和所有 \(Q\) 即得 (7)。

## 4. 逐点结果二　保留完整 μ 的双过半区间

取
\[
 c=0.0004,\quad D_0=N^{1/2-c},\quad D_*=N^{1/2+c},\quad
 \mathcal Q=[N^{1/2+3c},N^{1/2+4c}].
\]
**已证，GRH 下。** 对 \(q\in\mathcal Q,\ (q,N)=1,\ \mu^2(q)=1\)，(6) 中 \(P_{d\le D_*}\) 的逐模最大绝对值之和为 \(O(N^{1-0.000002})\)。这是对 \(\Lambda\) 的截断，保留了全 \(\mu\)、任意逐模端点和绝对值。以下给出证明。互反步骤参考 [Fouvry–Radziwiłł，§4.4，式 (36)–(40)](https://arxiv.org/pdf/1812.00562#page=12)，这里另行处理任意外权和大小为 \(N\) 的剩余类。

### 4.1 归结到矩形

由 (7) 只需 \(D_0<d\le D_*\)。分二进块 \(d\sim D,\ q\sim Q\)，区间可截短，令 \(K=N/Q,\ R=N^{c/10}\)。记 \(J\subset[1,K]\) 为任意区间。先证当 \(s\le N^{c/100}\) 时，对 \(|\lambda_d|,|\beta(q)|\le1\) 有
\[
 \left|\sum_{\substack{d\sim D\\(d,N)=1}}\lambda_d
 \sum_{\substack{k\in J\\s\mid k,\ (k,N)=1}}\mu(k)
 \sum_{\substack{q\sim Q\\qk\equiv N\bmod d}}\beta(q)\right|
 \le N^{1-c/20+o(1)}. \tag{8}
\]
允许用整块上的零系数截短。各尺寸端点相差常数倍无影响。

### 4.2 小分母投影

在全 \(q\sim Q\) 区间上把 \(\beta\) 正交投影到 \(e(aq/r)\) 张成的空间，取分母 \(r\le R\) 的各个既约频率，含零频。Gram 矩阵除以区间长度后，非对角项为 \(O(R^2/Q)\)，由几何和即可得到。行和误差 \(O(R^4/Q)=o(1)\)，故投影系数的二范数 \(O(1)\)、一范数 \(O(R)\)。记余项为 \(\beta_0\)，则 \(\|\beta_0\|_\infty\ll R,\ \|\beta_0\|_2^2\ll Q\)，且这些频率全部为零。

单个投影项仅对 \((k,d)=1\) 有贡献。沿 \(q\equiv N\bar k\bmod d\) 求和，得
\[
 1_{r\mid d}\frac Qd e(aN\bar k/r)+O(r).
\]
当 \(r\mid d\)，按 \(k\bmod r\) 分组，固定单位类后用 (3) 和特征正交，单类和 \(\ll\sqrt K N^{o(1)}\)。这里 \(s\mid k\) 时若 \(s\) 非平方自由则为零，否则令 \(k=sv\) 并限制 \((v,sNd)=1\)，非空时 \((s,d)=1\)。投影项总计
\[
 \ll N^{o(1)}(KDR^2+Q R^2\sqrt K),
\]
因 \(D/Q\ll N^{-2c}\) 而足够。

### 4.3 色散与零频

选非负光滑 \(\psi,\omega\)，前者支撑在 \([1/2,3]\) 并在 \([1,2]\) 上至少为 1，后者紧支撑并在 \([0,1]\) 上至少为 1。对余项用 Cauchy 去掉 \(d,k\) 的权。固定 \((d,N)=1\) 时每个 \(k\) 至多对应一个单位类，因此平方后可写为各单位类平方之和，**再**用非负性扩大 \(d,k\)。余项平方 \(\ll DK\,W\)，其中
\[
 W=\sum_{d\ge1}\psi(d/D)\sum_{a\bmod d}^{*}
 \left|\sum_{\substack{q\sim Q\\q\equiv a\bmod d}}\beta_0(q)\right|^2
 \sum_{k\equiv N\bar a\bmod d}\omega(k/K).
\]
不能先撤去 \((d,N)=1\) 再断言单位类唯一。对 \(k\) 用 Poisson 得频率 \(h\) 的因子 \((K/d)\widehat\omega(hK/d)e(hN\bar a/d)\)，此处 \(\widehat\omega(\xi)=\int\omega(t)e(-t\xi)\,dt\)。可截至 \(|h|\le H=(D/K)N^c\)，尾由任意阶分部积分控制。

零频可将单位类平方和扩大到所有类，用有限 Parseval 得
\[
 W_0\ll \frac KD\sum_{d\asymp D}\frac1d
 \sum_{j\bmod d}\left|\sum_q\beta_0(q)e(jq/d)\right|^2
 \ll N^{o(1)}\frac KD (Q^2/R+QD).
\]
末步把 \(j/d\) 约成分母 \(v\sim V>R/2\)，每个既约分数的总权 \(\ll1/V\)，再用第 2 节加性大筛。较小分母由正交投影精确消去。

非零频中 \(q_1=q_2\) 的部分可以用原和对角上界，因为减去的零频对角非负。按 \(d\mid N-kq\) 计数，\(kq=N\) 时另计 \(O(D\tau(N))\)。故此部分至多
\[
 N^{o(1)}R^2(KQ+D).
\]

### 4.4 非对角和 Kloosterman 分数

记 \(u=q_1>v=q_2\)，另一半由共轭处理。两者模 \(d\) 相同且为单位。写
\[
 u=ga,\quad v=gb,\quad (a,b)=1,\quad g=(u,v),\quad a-b=\ell d,\quad
 g\ell\ll Q/D\ll N^{5c}.
\]
取 \(g_1\) 为 \(g\) 中由 \(b\) 的素因子支撑的全部素数幂之积，\(g_2=g/g_1\)。于是 \((g_1,g_2)=1\)，令 \(m=g_1 b,\ j=g_2 a\)，有 \((m,j)=1,\ u=g_1 j\)，且 \((g_1,j)=(b,g_2)=1\)。逆元互反和中国剩余定理给出
\[
 \frac{\bar u}{d}\equiv\frac1{ud}-\frac{\overline{jd}}{g_1}
 +\frac{\ell\bar m}{j}-\frac{\overline{g_1d}\,\bar b}{g_2}\pmod1 . \tag{9}
\]
模 1 的项按零处理。先把 \(-\bar d/u\) 按 \(g_1,j\) 拆开，再用
\(\ell\bar m\equiv(a-b)\overline{g_1db}\pmod j\) 即得 (9)。固定 \(a,b\bmod g\ell\) 可决定 \(d\bmod g\)、\((d,g)=1\)、\(g_1,g_2\) 的支撑条件以及 (9) 中分母 \(g_1,g_2\) 两项。剩余的 \((a,b)=1\) 正由 \((m,j)=1\) 保证，且 \(d\mid a-b\) 自动使 \((d,ab)=1\)。因此分离后没有另外隐藏的联合互素条件。

对固定 \(h\ne0,g_1,g_2,\ell\) 和上述两个剩余类，取出 \(K/D\)。平滑部分为
\[
 \psi(d/D)\,(D/d)\,\widehat\omega(hK/d)\,e(hN/(ud)),\qquad d=(u-v)/(g\ell).
\]
在 \(u/Q,v/Q\) 上各微分至多一次的所有混合导数均 \(\ll N^{12c}\)。确实，\(Q/(g\ell D)\ll N^{5c}\)，\(|h|N/(QD)\le N^c\)，且 \(\widehat\omega\) 快速衰减。在支撑外用零延拓。二维分部求和把这部分去掉，代价 \(O(N^{12c})\)，仅留下两个区间各自截短的和。

剩余相位为 \(e(hN\ell\bar m/j)\)。在 (5) 中 \(M\asymp Q/g_2,\ J'\asymp Q/g_1,\ \vartheta=hN\ell\)，所以
\[
 MJ'\asymp Q^2/g\ll N^{1+8c},\quad M+J'\ll N^{1/2+4c},
 \quad |\vartheta|/(MJ')\ll N^c .
\]
两个序列均 \(\ll R\)，范数积至多 \(O(R^2\sqrt{MJ'})\)。由 (5)，每组在去平滑权后至多
\[
 N^{o(1)}R^2 N^{c/2}
 \left[(MJ')^{17/20}(M+J')^{1/4}+
 (MJ')^{7/8}(M+J')^{1/8}\right]
 \le N^{0.975+9c+o(1)}.
\]
组数至多 \(N^{21c+o(1)}\)，因为 \(H\ll N^{6c}\)，三因子 \(g_1g_2\ell\ll N^{5c}\) 共有 \(N^{5c+o(1)}\) 种，两个剩余类共 \(O(N^{10c})\) 种。合计
\[
 |W_{\ne0,\mathrm{off}}|\le (K/D)\,N^{0.975+42c+o(1)}
 =(K/D)\,N^{0.9918+o(1)}.
\]
三部分相加 \(W\ll(KQ^2/D)N^{-c/10+o(1)}\)，其中对角相对代价 \(\ll R^2 D/Q+R^2 D^2/(KQ^2)\)。这证明 (8)。

### 4.5 互素与逐模截断

先固定逐 \(q\) 符号和逐 \(q\) 的 \(k\) 区间，始终限制 \(1\le N-qk\le y_q\)。把 \([1,K]\) 分成约 \(N^{c/100}\) 个等长小区间。每个 \(q\) 至多有两段残缺，按 \(\tau(N-qk)\) 平凡计数，总代价 \(\ll N^{1-c/100+o(1)}\)。整段是否被选中进入 \(\beta(q)\)。再用 \(\sum_{s\mid(q,k)}\mu(s)\)，\(s>N^{c/100}\) 的总代价由 \(\sum_s (2Q/s)(K/s)\) 的相应尾界控制，同样为 \(N^{1-c/100+o(1)}\)。其余在 (8) 中取 \(\lambda_d=\mu(d)\log d/L\)，累计两次枚举后仍有 \(N^{1-3c/100+o(1)}\) 的界。乘回 \(L\)，合并所有二进块及 (7)，得到第 4 节开头的保守指数。

这里用到了未加权整数类计数、沿完整等差数列的几何和以及对完整 \(k\) 格点的 Poisson 求和。允许任意 \(\beta\) 的原因是小分母投影和对另一个变量的 (3)，没有假定对偶符号可良分解。

### 4.6 改进范围　合并各剩余类的二范数

**已证，GRH 下。** 本节和 4.7 均沿用 (2) 的 \((q,N)=1,\ \mu^2(q)=1\)。对全部这样的 \(q\le N^{0.51}\) 令 \(Q=2^{\lfloor\log_2 q\rfloor}\)，并取
\[
 A_q=\max(D_0,Q N^{-c}).
\]
将 (6) 中的 \(P\) 截至 \(d\le A_q\)，仍有 \(O(N^{1-0.000002})\) 的逐模最大绝对值之和。特别地，\(N^{0.5012}\le q\le N^{0.51}\) 时 \(A_q\ge N^{0.5004}\)（充分大 \(N\)）。本节给出替换 4.4 后半部分的推导。

只考虑有新增区间的 \(Q>\sqrt N\)，此时 \(Q\le N^{0.51}\)，\(K=N/Q\)，\(D_0\ll D\le QN^{-c}\)。保持 \(R=N^{c/10}\)，4.2 和 4.3 仍有效，投影项中的 \(DR^2/Q\ll N^{-4c/5}\)。改取 \(H=(D/K)N^\varepsilon\)，此处 \(\varepsilon>0\) 任意小。若 \(H<1\)，所有非零频均在可忽略尾部。否则，仍用 (9) 和 (5)，但作如下两处改动。

第一，光滑权使用独立坐标 \(x=u/Q,z=d/D\)。加固定光滑外截断使 \(x\) 在紧区间内并远离零。所得函数为
\[
 \psi(z)z^{-1}\widehat\omega(hK/(Dz))e(hN/(QD xz))
\]
乘以外截断。总阶不超过 2 的导数为 \(O(N^{2\varepsilon})\)，由 Plancherel 和 Cauchy 配权 \((1+|\xi|^2)^{-1}\)（在二维中平方可积）知变换一范数亦然。代回 \(z=(u-v)/(g\ell D)\)，每个线性相位仍分成 \(u,v\) 两侧，不损失 \(Q/D\)。并且 \(|h|N\ell/(MJ')\ll N^\varepsilon\)。

第二，令 \(B_g^2=\sum_{q\sim Q,\ g\mid q}|\beta_0(q)|^2\)。固定 \(g_1,g_2,\ell,h\)，在每个 \(a,b\bmod g\ell\) 上，(5) 除去两个系数二范数后的因子至多 \(N^{O(\varepsilon)}Q^{19/20}\)，因为 \(M,J'\ll Q\)。按 \(a\) 的各类把第一侧系数二范数记为 \(x_i\)，按 \(b\) 各类把另一侧记为 \(y_j\)，各自平方和至多 \(B_g^2\)。兼容的类必须 \(i\equiv j\bmod\ell\)，每行每列至多 \(g\) 个，故 \(\sum_{\rm compatible}x_i y_j\le g B_g^2\)。其他筛选条件只会舍去一些配对。这也适用于分离光滑因子后，因为附加相位模长为 1。

于是，对 \(g_1g_2=g\) 至多付出 \(\tau(g)\)，对 \(\ell\) 至多付出 \(O(Q/(gD))\)。由
\(\sum_g B_g^2\le\sum_q\tau(q)|\beta_0(q)|^2\ll QN^{o(1)}\)，得
\[
 |W_{\ne0,\mathrm{off}}|
 \ll N^{O(\varepsilon)+o(1)}(K/D)H Q^{19/20}\,(Q/D)\,Q
 \le N^{O(\varepsilon)+o(1)}Q^{39/20}(Q/D).
\]
乘回 \(DK\) 后至多 \(N^{1+o(1)}Q^{39/20}\le N^{1.9945+o(1)}\)，这里任意缩小了 \(\varepsilon\)。其余项仍满足 (8)，4.5 的网格和容斥不变。结合 (7) 即得改进范围。这个计算仍需要 \(D/Q\) 小，因为零频有 \(QD\) 项、对角有 \(KQ\) 项。

### 4.7 交换长短变量

还可在 \(N^{0.488}\le Q<\sqrt N\) 上把 \(A_q\) 改成
\[
 A_q=\max(D_0,\min(N^{0.51},K N^{-c})),\qquad K=N/Q .
\]
证明如下。在 4.5 的网格和容斥之前，去掉 \(k<K N^{-c/10}\)，由 \(d\mid N-qk\) 的重数，总误差 \(\ll N^{1-c/10+o(1)}\)。其余切为 \(k\sim P\)，故 \(P\gg K N^{-c/10}\)。在每个矩形中以 \(k\) 为长变量，\(q\) 为短变量。长变量系数为
\(\mu(k)1_{(k,N)=1}1_{s\mid k}1_{k\in J}\)，短变量系数任意。对 \(d,q\) 作 Cauchy，按 4.3 先分单位类再放大，Poisson 变量为 \(q\)。

此时无需投影。长变量系数在分母 \(v\le R\) 的任意加性频率处为 \(O(v\sqrt P N^{o(1)})\)。非零项中 \(s\) 必平方自由且与 \(N\) 互素。先写 \(k=sw\)，限 \((w,sN)=1\)，再分 \(h=(w,v)\)，写 \(w=hu\) 后 \((u,v/h)=1\)。由 \(\mu(w)=\mu(h)\mu(u)1_{(u,h)=1}\) 只需平方自由的 \(h\)，每个单位类用特征正交及 (3) 即得。故零频中原先由于投影而删除的小分母只多出
\[
 O\left(N^{o(1)}(Q/D)\,R^3 P\right)
\]
（每个分母 \(v\) 的总重数因子为 \(O(1/v)\)，每个分母至多 \(v\) 个频率）。其他零频估计及对角界中用 \(P,Q\) 替换原来的 \(Q,K\)。因 \(D/P\ll N^{-9c/10}\)，仍达到所需节省。

非对角沿用 4.6，只需注意互反相位中仍是 \(N\)。现在 \(H=(D/Q)N^\varepsilon\)，乘子比和光滑相位的规模至多 \(N^\varepsilon N/(PQ)\)。二维傅里叶分离损失其平方，(5) 多付其平方根。乘回 Cauchy 的 \(DQ\)，总平方界为
\[
 N^{o(1)} P Q\, P^{39/20}\left(\frac N{PQ}\right)^{5/2}
 \ll N^{1+0.512(39/20)+c/4+o(1)}=N^{1.9985+o(1)} .
\]
整段有与 (8) 相同的 \(N^{1-c/20+o(1)}\) 上界，再用 4.5 即可。两侧结果都只处理了 \(d\) 的有限范围。

## 5. 逐点结果三　μ 侧的自由变量段

从这里到第 6 节固定 \(\sigma=0.51\)，采用 4.6 的 \(A_q\)，并在 4.7 的区间使用改进值。定义
\[
 U=N^{0.001},\qquad B_q=\max(N^{0.51},N^{0.996}/q),\qquad
 \rho_U=1*\mu_{\le U}*\mu_{\le U},\quad
 \gamma_U=1*\mu_{>U}*\mu_{>U}.
\]
星号为 Dirichlet 卷积，\(1\) 为常数函数，\(\mu_{\le U}(a)=\mu(a)1_{a\le U}\)。由 \(1*\mu=\mathbf1_{\{1\}}\) 展开平方，得到 Vaughan 型恒等式
\[
 \mu=2\mu_{\le U}-\rho_U+\gamma_U . \tag{10}
\]
这是在 \(k\) 上分解。把 \(k=abt\) 代回时必须保留 \(d\mid N-qabt\)。\(2\mu_{\le U}\) 对所有 \(d\) 合计仅 \(N^{0.511+o(1)}\)。

也可作 Heath-Brown 型多项分解。对 \(k\le Y\)，固定正整数 \(J\)，取 \(V=Y^{1/J}\)，有
\[
 \mu(k)=\sum_{j=1}^J(-1)^{j-1}\binom Jj
 \left(1^{*(j-1)}*\mu_{\le V}^{*j}\right)(k).
\]
这里零次卷积幂为卷积单位 \(\mathbf1_{\{1\}}\)。把 \(\mu*(\mathbf1_{\{1\}}-1*\mu_{\le V})^{*J}\) 展开即证，因为括号支撑在 \(>V\)，其 \(J\) 次卷积幂支撑在 \(>Y\)。形式上可以分组为双线性和。对每个 \(j\ge2\)，若抽出一个权为 1 的变量，剩余乘积并无统一的小上界，抽出的变量也可能只有常数长度。第 5 节的频率预算并不覆盖所有这样的组。

**已证，GRH 下。** (6) 中把 \(\mu(k)P(n)\) 换成 \(\rho_U(k)P_{A_q<d\le B_q}(n)\)，逐模最大绝对值之和 \(\ll N^{1-0.00005}\)。

证明如下。保留 \((d,N)=1\)，令 \(k=abt,\ a,b\le U,\ (ab,qN)=1\)，权 \(\mu(a)\mu(b)\)。用 \(\sum_{e\mid(t,qN)}\mu(e)\) 处理 \(t\)。于是 \(r=qabe\)，求和变量 \(n\) 满足
\[
 1\le n\le y_q<N,\qquad n\equiv0\bmod d,\quad n\equiv N\bmod r.
\]
这两类相容当且仅当 \((d,r)=1\)，因为 \((d,N)=1\)。此时 \(n/(dr)\equiv N\bar d/r\bmod1\)。\(e>U\) 的代价至多
\[
 N^{o(1)}\sum_{q\le N^{0.51}}\sum_{a,b\le U}
 \sum_{\substack{e\mid qN\\ e>U}}\frac N{qabe}
 \ll N^{0.999+o(1)}
\]
因为 \(t/e\ge1\)，每个 \(n\) 的 \(d\) 权至多 \(N^{o(1)}\)。

先看 \(N^{0.51}<d\le N^{0.996}/q\)。按 \(y_q/(dr)+O(1)\) 计数。总取整误差至多
\(\sum_q U^2\tau(qN)N^{0.996}/q\ll N^{0.998+o(1)}\)。
主项由 (3) 和分部求和，在每个 \(d\sim D\) 上用
\[
 \left|\sum_{\substack{d\in I\subset[D,2D]\\(d,Nr)=1}}
 \frac{\mu(d)\log d}d\right|\ll D^{-1/2}N^{o(1)} \tag{11}
\]
即可，这里的 \(I\) 是区间。其余变量的 \(1/r\) 权之和为 \(N^{o(1)}\)。

剩下 \(A_q<d\le N^{0.51}\)。设 \(\kappa=0.0001\)，按截点 \(y_q/N\) 分成 \(O(N^\kappa)\) 个网格，取支撑在 \((0,1)\) 的光滑函数 \(W(n/N)\) 近似每格的共同初段，端部过渡宽度 \(O(N^{-\kappa})\)，满足 \(\|W^{(j)}\|_\infty\ll_j N^{j\kappa}\)。只在两段总长 \(O(N^{1-\kappa})\) 内不同。按原 \(n\equiv N\bmod q\) 计数，所有 \(a,b,e,d\) 的重数由 \(k,n\) 的除数函数固定次幂控制，因此全部网格合计误差 \(\ll N^{1-\kappa+o(1)}\)。先按 \(q\) 的二进区间分开，保证 \(A_q\) 固定。

对固定网格及 \(d\sim D,r\sim R'\)，对偶权和 \(q,a,b,e\) 的所有限制合并成 \(r\) 的系数，大小 \(\le\tau_4(r)=N^{o(1)}\)。\(d\) 的权为 \(\mu(d)\log d\,1_{(d,N)=1}\)。Poisson 给
\[
 \frac N{dr}\sum_{h\in\mathbb Z}\widehat W(hN/(dr))e(hN\bar d/r).
\]
零频由 (11) 总计 \(\ll N^{1+\kappa+o(1)}D_0^{-1/2}\)。令 \(Z=DR'\)，非零频可限至 \(0<|h|\le 4ZN^{-1+2\kappa}\)，尾部由任意阶分部积分得到任意幂节省。对固定 \(h\)，光滑因子可用 \(\log(dr/Z)\) 的傅里叶积分分离，代价 \(O(N^{2\kappa})\)。具体地，在 \([0,\log4]\) 上将 \(z\mapsto\widehat W(hN e^{-z}/Z)\) 乘以固定光滑外截断，函数及一阶导数为 \(O(N^{2\kappa})\)，故变换的一范数由 Cauchy 与 Plancherel 也是该量级。

在 (5) 取 \(\vartheta=hN\)，乘子因子 \(\ll N^\kappa\)。把范数、\(N/Z\)、频率个数、网格数和分离代价全部乘回，非零频误差为
\[
 \ll N^{6\kappa+o(1)}
 \left[Z^{17/20}(D+R')^{1/4}+Z^{7/8}(D+R')^{1/8}\right].
\]
这里 \(D\ll N^{0.51}, R'\ll N^{0.513}, Z\ll N^{1.023}\)。第一项指数 \(0.85(1.023)+0.25(0.513)+0.0006=0.9984\)，第二项更小。与平滑和容斥误差合并即证。

## 6. 第一个未闭合的估计

**断点。** 令 \(n=N-qk\)，记
\[
 \mathcal R_q(y)=\sum_{\substack{k\ge1,\ 1\le n\le y\\(k,qN)=1}}
 \left[\gamma_U(k)P_{d>A_q}(n)-\rho_U(k)P_{d>B_q}(n)\right].
\]
由 (6)–(11) 及三角不等式，存在绝对 \(\nu>0\) 使
\[
 \left|E_{0.51}(N)-
 \sum_{\substack{q\le N^{0.51}\\(q,N)=1\\\mu^2(q)=1}}\max_{0\le y<N}|\mathcal R_q(y)|\right|
 \ll N^{1-\nu}. \tag{12}
\]
因此此路线剩下的精确要求是 (12) 中的余项和对每个固定 \(A>0\) 都为 \(O_A(NL^{-A})\)。没有证明这一步。选 \(0.51\) 为具体工作水平，任务只要求某个固定 \(\sigma>1/2\)。即使把水平降到任意接近 \(1/2\)，\(q=1\) 仍在 (2) 中。

**可保证的逐点基线。** 这里可以自证 \(E_\sigma\ll_\sigma NL\)。固定 \(q\le N^\sigma,\ (q,N)=1\)，令 \(Y=N/q,\ z=Y^{1/8}\)，取 \(j\le z\) 中与 \(q\) 互素的平方自由数为集合 \(\mathcal J\)。写
\[
 G=\sum_{j\in\mathcal J}1/\varphi(j),\quad t_j=\mu(j)/(\varphi(j)G),\quad
 b_d=d\sum_{j\in\mathcal J,d\mid j}\mu(j/d)t_j .
\]
则 \(b_1=1,\ |b_d|\le d\)。按去掉 \(q\) 的素因子后的根基分组，\(\sum_{n\le z}1/n\le(q/\varphi(q))G\)。用 \((\sum_{d\mid n}b_d)^2\) 上界 \(n>z\) 的素数指示，按 \(n\equiv N\bmod q\) 计数，得素数个数至多
\[
 z+Y\sum_{d,e\in\mathcal J} b_d b_e/[d,e]+O(z^4)=z+Y/G+O(z^4).
\]
这里用 \((d,e)=\sum_{j\mid d,e}\varphi(j)\) 和 \(\sum_{j\mid d}b_d/d=t_j\)（后一和为固定 \(j\) 对全部倍数 \(d\) 求和）。乘 \(L\) 后为 \(O_\sigma(N/\varphi(q))\)。高次素数幂按 \(q\mid N-n\) 的重数合计仅 \(N^{1/2+o(1)}\)。于是得到所述基线，也给出 (12) 的逐点上界 \(O(NL)\)，距要求差 \(L^{A+1}\) 的上界因子。这只是已推导的差距，不能当作不可能性下界。

### 6.1 一个可具体定位的 Type II 困难

在 (12) 的 \(\gamma_U\) 项，取 \(q=1,\ y=N-1,\ k=abt,\ t=1\)。设 \(M=\sqrt N,\ I=[3M/4,4M/5],\ J=[M,11M/10]\)，取 \(a,b\in I,\ d\in J\)，则 \(a,b>U,\ d>A_1,\ ab<N\)。这个子和为
\[
 C=\sum_{\substack{d\in J\\(d,N)=1}}\mu(d)\log d
 \sum_{\substack{a,b\in I\\(ab,N)=1\\ab\equiv N\bmod d}}\mu(a)\mu(b).
\]
令 \(v_j=\mu(j)1_{j\in I,(j,N)=1}\)。加性正交给出精确的 Kloosterman 分数形式
\[
 C=\sum_{\substack{d\in J\\(d,N)=1}}\frac{\mu(d)\log d}{d}
 \sum_{h\bmod d}
 \left(\sum_{\substack{a\in I\\(a,d)=1}}v_a e(hN\bar a/d)\right)
 \left(\sum_{b\in I} v_b e(-hb/d)\right). \tag{13}
\]
取平衡代表元。由 (3) 和分部求和，第二括号在 \(|h|\le N^{0.1}\) 时至多 \(N^{1/4+o(1)}(1+|h|)\)。第一括号平凡界 \(O(\sqrt N)\)，故低频贡献 \(O(N^{0.95+o(1)})\)。

**若逐块取绝对值，尚需证明** (13) 中 \(|h|>N^{0.1}\) 部分为 \(O_A(NL^{-A})\)。两个括号分别对 \(h\) 作 Parseval，因 \(I\) 长度小于 \(d\) 且 \(N\) 为模 \(d\) 单位，各自平方和至多 \(d|I\cap\mathbb Z|\)。Cauchy 后只得 \(O(NL)\)。第二括号是依赖 \(h,d\) 的联合系数，不能作为 (5) 三线性原式中的独立频率系数。在 \(|h|\asymp d\) 时，直接固定 \(h\) 用 (5) 的乘子代价也达 \(N^{1/4}\)。这一子块的逐项要求是该证明策略的充分条件之一，不能据此断言其他块间不存在抵消。

### 6.2 与 BFI、Maynard 谱估计的具体关系

[Maynard II，定义 1、2，定理 A、1.1](https://arxiv.org/pdf/2006.07088#page=2) 记载的 BFI 版和 Maynard 版分别要求二重和三重良分解权。对固定非零整数 \(a\) 和任意 \(A,\varepsilon>0\)，比较的是
\[
 \left|\sum_{q\le Q,(q,a)=1}\lambda_q
 (\pi(x;q,a)-\pi(x)/\varphi(q))\right|
 \ll_{a,A,\varepsilon} x(\log x)^{-A},
\]
范围分别 \(Q\le x^{4/7-\varepsilon}\)、\(Q\le x^{3/5-\varepsilon}\)。每种 \(Q=\prod_{i=1}^jQ_i,\ Q_i\ge1\) 都须能把 \(\lambda\) 写成 \(j\) 个支撑在 \([1,Q_i]\)、模长至多 1 的序列的 Dirichlet 卷积。取平均分解可知大于 \(Q^{1/j}\) 的素数模数权必为零。逐模符号并无这个性质，且这里的 \(N\) 随尺度变化。

若直接在 \(\Lambda\) 的双线性变量 \(uv\) 上操作，对 \(u\) 一侧用 Cauchy 后，展开平方时有
\(\mu(N-uv_1)\mu(N-uv_2)\) 留在 \(u\) 的 CRT 类中。[Maynard II，引理 6.3、6.12](https://arxiv.org/html/2006.07088v1#S6) 的 Poisson 截频要求原来的 \(u\) 权是尺度 \(U\) 上的光滑函数，归一化各阶导数至多对数幂，才可在模 \(l\) 时保留到 \(l x^\varepsilon/U\) 一带。其转述的 Deshouillers–Iwaniec 估计中，任意系数只依赖 \(j,r,s\)，另两变量必须带光滑权。具体说，五个二进尺度 \(C,D,R,S,T\ll x^{O(1)}\)，\(|b_{j,r,s}|\le1\)，\(g\) 光滑支撑于 \([1/2,5/2]^2\)，有
\[
 \left|\sum_{\substack{r\sim R,s\sim S\\(r,s)=1}}\sum_{j\sim T}b_{j,r,s}
 \sum_{\substack{u\sim C,v\sim D\\(rv,su)=1}}
 g(u/C,v/D)e(j\overline{vr}/(us))\right|\ll_{g,\varepsilon}
 x^\varepsilon\|b\|_2\mathscr J ,
\]
\[
 \mathscr J^2=CS(RS+T)(C+DR)+C^2DS\sqrt{(RS+T)R}+D^2TR .
\]
这里按 Maynard 的转述比较，未直接引用 DI 原刊。把非光滑的反射权放到 \(g\) 内失去导数控制，放到 \(b\) 内又引入了未允许的变量。第 4 节能成功的原因是先把 \(N-n=qk\) 写出，再通过 Cauchy 去掉一侧权，恢复一条可完整求和的等差数列。超出证明范围时，\(D\asymp Q\) 会使 4.3 的零频及对角失去节省。若在第 5 节试图放大 \(r\)，(5) 所给第一项要求 \(Z^{17/20}(D+R')^{1/4}\) 比 \(N\) 小才能由该上界推出节省。比如 \(D=R'=N^{0.6}\) 时该表达式已为 \(N^{1.17}\)，还未计分离损失。

另作量级比较。[Aquila，2026 年 12 月 10 日预印本，定理 A (J)](https://hexagonmath.org/pdf/2612.00985v1#page=1) 取其辅助模数全为 1，对任意固定 \(\theta<1\)（正）及平方自由、与 \(N\) 互素的 \(q\le N^\theta\) 的任意子集 \(\mathcal D\)，其声称的素数版上界为
\[
 NL^{-b}\sum_{q\in\mathcal D}1/\varphi(q)+NL^{-A}
\]
乘参数相关常数。除无零区外，该文第一套条件还假设其所列的行列式论证成立，给 \(0<b<1/10\)，第二套还依赖额外的仿射行列式论证，给 \(0<b<1/2\)。这些额外论证在这里未核验，未用作输入。即使套用该显示式，整段直接求和也只给 \(O(NL^{1-b})\)，仍有任意对数幂的缺口。

### 6.3 直接截频失效的一个检验

取 \(M\asymp N^{2/3}\)（例如 \(M=N^{2/3}\)），\(v_i\) 为与 \(N\) 互素的奇数，大小在 \([N^{1/3}/10,N^{1/3}/5]\)。令 \(w\) 为光滑支撑于 \([1,2]\) 且有固定非空平台的函数。在长度 \(l>3M\) 的循环群上将
\(F(u)=w(u/M)\mu(N-uv_1)\mu(N-uv_2)\)
从支撑区间外补零。每四个连续整数至少有一个零点，因为 \(u\equiv N\bmod4\) 时两个差都被 4 整除。平台上仍有 \(\gg M\) 个非零点。奇素数 \(p\) 的平方最多排除两个类，连同 4 的排除比例至多 \(1/4+2\sum_{j\ge3,\ j\ {\rm odd}}j^{-2}<1\)，累计取整误差 \(O(\sqrt N)\)。

从前一个零点作差并用 Cauchy 得 \(\sum |F(u+1)-F(u)|^2\ge\sum |F(u)|^2/16\)。Parseval 后，乘子 \(4\sin^2(\pi h/l)\) 在 \(|h|<0.01l\) 时小于 \(1/16\)，全域至多 4，故 \(|h|\ge0.01l\) 必有固定正比例的平方能量。这个检验只否定对裸扭曲权照搬光滑低频近似。它不否定先分剩余类、利用平均或保留相位后的抵消。

## 7. 保留完整权和独立截点的例外集

**已证，GRH 下。** 固定 \(0<\sigma<1\)。对全部整数 \(X\le N\le2X\)，有
\[
 \sum_{X\le N\le2X}\big(D_\sigma(N)^2+E_\sigma(N)^2\big)
 \ll_{\sigma,\varepsilon} X^{2+\varepsilon}(\sqrt X+X^\sigma). \tag{14}
\]
所以对每个固定 \(A,\varepsilon>0\)，不满足 \(D_\sigma(N)\le N/(\log N)^A\) 的偶数至多 \(O_{A,\sigma,\varepsilon}(X^{\max(1/2,\sigma)+\varepsilon})\) 个。这里允许例外集随 \(A\) 改变。

### 7.1 角色和的局部均方

取固定紧支撑于 \((0,\infty)\) 的光滑 \(w\)。对 \(1\ll V\ll X\) （允许常数级 \(V\)），\(1\le T\ll X^{O(1)}\) 和任意模 \(\le X^{O(1)}\) 的特征，令
\[
 F(z)=\sum_u\mu(u)\chi(u)w(u/V)e(zu/V).
\]
则
\[
 \int_{-T}^T (|F(z)|^2+|F'(z)|^2)\,dz\ll_{w,\varepsilon} X^\varepsilon V T. \tag{15}
\]
导数只把 \(w(x)\) 换成 \(2\pi i xw(x)\)。由 Mellin 反演、引理 3.2 的倒 \(L\) 界和移线，取 \(\varsigma=1/2+\eta\)，
\[
 F(z)=\frac{V^\varsigma}{2\pi}\int_{\mathbb R}
 \frac{V^{it}}{L(\varsigma+it,\chi)}
 \int_0^\infty w(x)x^{\varsigma-1+it}e(zx)\,dx\,dt .
\]
在 \(|z|\le T\) 可截至 \(|t|\le T X^\eta\)，截外对 \(t\log x+2\pi zx\) 重复分部积分，误差任意幂小。交换截后积分，对外层函数的 \(z\) 积分扩展至全轴用 Plancherel，再在 \(\log x\) 上用 Plancherel，得到上界
\[
 \ll_w V^{2\varsigma}\int_{|t|\le T X^\eta}|L(\varsigma+it,\chi)|^{-2}dt+O(X^{-10}).
\]
只将截断后的积分扩展至全轴。取充分小 \(\eta\) 即证 (15)。没有关于零点留数的假设。

### 7.2 同时对多个乘数求平方和

对 \(s\sim S,\ u\asymp V,\ SV\ll X\) 有一致界
\[
 \sup_{\alpha\in\mathbb R}\sum_{s\sim S}
 \left|\sum_u\mu(u)w(u/V)e(su\alpha)\right|^2
 \ll_\varepsilon X^\varepsilon V(S+\sqrt X). \tag{16}
\]
取 \(\alpha=a/r+\beta,\ (a,r)=1,\ r\le\sqrt X,\ |\beta|\ll1/(r\sqrt X)\)，由抽屉原理可取。设
\(T=1+SV|\beta|\)，则 \(rT\ll\sqrt X\)。对每个 \(b\bmod r\) 写
\[
 F_b(z)=\sum_u\mu(u)w(u/V)e(abu/r+zu/V).
\]
同一类 \(s\equiv b\bmod r\) 的采样点为 \(z=Vs\beta\)。任意单位区间内点数至多 \(O(1+S/(rT))\)。在 \(T\le2\) 时数整类即可，包括 \(\beta=0\)，其余用间距 \(Vr|\beta|\)。每个单位区间上的模平方上确界受该区间 \(|F_b|^2+|F'_b|^2\) 的积分乘常数控制。因此只需估计
\[
 \sum_{b\bmod r}\int_{|z|\le 3T} (|F_b(z)|^2+|F'_b(z)|^2)\,dz .
\]

对 \(b\) 用加性正交，按 \(h=(u,r)\) 分拆，再对模 \(r/h\) 的单位群用乘性正交，得
\[
 \sum_{b\bmod r}|F_b(z)|^2=
 r\sum_{h\mid r}\frac{\mu^2(h)}{\varphi(r/h)}
 \sum_{\chi\bmod r/h}
 \left|\sum_v\mu(v)\chi(v)1_{(v,h)=1}
 w(v/(V/h))e(zv/(V/h))\right|^2.
\]
这是因为写 \(u=hv\) 后 \((v,r/h)=1\) 且 \(\mu(hv)=\mu(h)\mu(v)1_{(v,h)=1}\)。新特征可取模 \(r\)；若 \(V/h\) 太小则和为空。对导数同理。由 (15) 积分总计 \(\ll X^\varepsilon rVT\)，乘采样重数得 \(O(X^\varepsilon V(S+rT))\)，证得 (16)。

### 7.3 倍数条件和最大截点

固定 \(W\in C_c^\infty(\mathbb R)\)，在 \([0,2]\) 上取 1，非负半轴支撑至 3。置
\[
 G_q(\alpha)=\sum_{m\ge1,\ q\mid m}\mu(m)W(m/X)e(m\alpha),\qquad
 H_s(\alpha)=\sum_u\mu(u)W(su/X)e(su\alpha).
\]
对所有 \(q\)，有
\[
 G_q(\alpha)=\mu(q)\sum_{\substack{d\mid q^\infty\\qd\le3X}} H_{qd}(\alpha).
\]
记号 \(d\mid q^\infty\) 表示每个素因子都整除 \(q\)。恒等式由
\(\mu(k)1_{(k,q)=1}=(\mu*1_{d\mid q^\infty})(k)\) 逐素数验证。每个 \(q\) 允许的 \(d\) 个数为 \(X^{o(1)}\)，因为对任意固定 \(\eta>0\) 至多
\((3X)^\eta\prod_{p\mid q}(1-p^{-\eta})^{-1}\)，而 \(\omega(q)\ll\log X/\log\log X\) 可由 \(\omega(q)!\le q\) 推得。合并 \(s=qd\) 的重数至多 \(\tau(s)\)。故由 Cauchy，
\[
 \sum_{q\sim Q}|G_q(\alpha)|^2\ll X^{o(1)}
 \sum_{Q\le s\le3X}|H_s(\alpha)|^2 .
\]
在 \(s\sim S\) 时对 \(u\) 作光滑二进分割，只留 \(V\ll X/S\)。用 \(W(su/X)=\int\widehat W(t)e(tsu/X)\,dt\) 把频率平移至 \(\alpha+t/X\)。Minkowski 只多付固定的 \(\|\widehat W\|_1\)。应用 (16) 后对 \(S,V\) 求和，得到
\[
 \sup_\alpha\sum_{q\sim Q}|G_q(\alpha)|^2
 \ll_\varepsilon X^\varepsilon(X+X^{3/2}/Q). \tag{17}
\]

取 \(I\subset[1,2X]\) 的任一整数区间，\(P_I^+(\alpha)=\sum_{n\in I}\Lambda(n)e(n\alpha)\)。乘积 \(P_I^+G_q\) 的第 \(N\) 个系数正是限定 \(n\in I,\ n<N\) 的 \(T_q\)，因为 \(m=N-n\) 正且小于 \(2X\)。对 \(N\) 用 Parseval、对 \(q\) 求和，再用 (17)，得上界
\[
 \sum_{q\sim Q}\sum_{X\le N\le2X}
 |[e(N\alpha)]P_I^+G_q|^2
 \ll X^\varepsilon(X+X^{3/2}/Q)\sum_{n\in I}\Lambda(n)^2.
\]
把 \([1,\lfloor2X\rfloor]\) 补零到二的幂，按二分树分割。任意初段由每层至多一个区间组成，故各个 \(N,q\) 的最大值平方至多 \(O(\log X)\) 乘全树各区间的平方和。每层不交，\(\sum_{n\le2X}\Lambda(n)^2\ll X\log^2 X\)。最后用 Cauchy 将每块 \(q\) 的平方和变成绝对值和的平方，付出 \(O(Q)\)，对 \(Q\le(2X)^\sigma\) 合并即得 (14) 的 \(E_\sigma\) 部分。互素限制可在非负和里去掉。由第 1 节 \(D_\sigma\ll L E_\sigma\)，证毕。

**量词限制。** (14) 保留完整权、所有模数及逐模最大截点。把平方和粗用于一个 \(N\) 只给 \(X^{1+\max(1/2,\sigma)/2+o(1)}\)，甚至弱于第 6 节的逐点基线，因此不能据此排除最后一个例外。

## 8. 核验边界与来源

脚本另以有理数核对 (9) 两边相差整数，枚举 \(1\le v<u\le160,\ (d,u)=1,\ gd\mid u-v\) 的 41,330 个情形，含 343 个 \(g_1>1,\ g_2>1\) 的情形。

- 伴随脚本 `route_D_checks.py` 用有理数乘积核对线性对数和，对 \(10\le N\le120\) 的偶数、\(q\le N^{0.65}\) 且 \((q,N)=1\) 遍历正整数截点。脚本用小整数的替代切点来使各段非空，验证的是恒等式。它另验 \(N=10,\alpha=2\) 的移动截断差为 \(2(\log2)^2\)。
- 直接核读 Huang–Li v2、Moya 的 Zenodo PDF、He–Huang、Bettin–Chandee、Maynard II、Fouvry–Radziwiłł 相关章节。BFI 和 DI 原刊未另开，所涉及的陈述按 Maynard 转述。采用的分析输入是 GRH、倒 \(L\) 界和 (5)。没有把尚待核验的近期预印本当作定理。
- 阻碍判断仅针对上述色散步骤。没有从影子模型推断原命题为假，也没有将带例外集的结论充当逐点证明。
