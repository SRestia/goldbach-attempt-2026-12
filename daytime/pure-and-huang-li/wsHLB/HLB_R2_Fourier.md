# 第二轮补充证明：逐模符号下可消去的有理弧

## 1. 结果与未解决部分

以下只使用题设 GRH 和第一轮 HLB_report.md 中已给出推导的初等工具。令 \(N\) 是任意充分大偶数，\(L=\log N\)，\(Q=N^\beta,\ 1/2<\beta<1\) 固定。令 \(D,z,\mathcal C,H_D\) 与第一轮第 3 节相同，特别地 \(z>\exp(\sqrt L)\)。写
\[
 F(n)=1_{\mathcal C}(n)H_D(n)\log n,\qquad
 B(m)=\mu(m)\sum_{\substack{q\mid m,\ q\le Q\\(q,N)=1}}a_q,\qquad |a_q|\le1 .
\]
记 \(e(x)=\exp(2\pi i x)\)，\(\widehat c(\theta)=\sum_{1\le n<N}c(n)e(n\theta)\)。圆周上的距离记作 \(\|\cdot\|\)。定义
\[
 \mathfrak M(H)=
 \bigcup_{\substack{1\le r\le\sqrt N/L^H\\ a\bmod r,\ (a,r)=1}}
 \{\theta:\|\theta-a/r\|\le 2/(r\sqrt N)\}.
\]
**定理（已证，GRH）。** 对每个固定 \(A>0\)，可取常数 \(H=H(A)>0\)，使
\[
 \sum_{\substack{2\le q\le Q\\(q,N)=1}}\log q
 \left|\int_{\mathfrak M(H)}
 \widehat F(\theta)
 \sum_{\substack{1\le m<N\\ q\mid m}}\mu(m)e(m\theta)
 e(-N\theta)\,d\theta\right|
 \ll_{A,\beta,\delta}N L^{-A}. \tag{1}
\]
任意限制 \(q\) 子集依然成立。由第一轮最小素因子配对，换成全圆积分就得到 (B) 的内和。故对 (B) 只剩 \(\mathfrak m(H)=\mathbb R/\mathbb Z\setminus\mathfrak M(H)\) 上的同一估计，所需精度为 \(o(N)\)。按 Dirichlet 逼近（把 \(0,\theta,\ldots,\lfloor\sqrt N\rfloor\theta\) 放入等长小区间），该补集每个点都有一个既约逼近满足
\[
 \sqrt N/L^H<r\le\sqrt N,\qquad
 \|\theta-a/r\|\le 2/(r\sqrt N).
\]
这只压窄了逼近分母，未压小剩余集合的测度。事实上 \(|\mathfrak M(H)|\ll L^{-H}\)。补集上的消去仍为断点。

下文 \(L^C\) 表示某个固定次幂，各处的 \(C\) 可增大，不依赖 \(A,H\)。所有区间端点均可以是实数，整系数和按整数截断。记 \(\|f\|_T=(\int_{-T/N}^{T/N}|f(\alpha)|^2d\alpha)^{1/2}\)。

## 2. 用到的估计

### 2.1 非主特征的素数多项式

若 \(\chi\bmod k\) 非主，\(k\le N^C\)，\(|t|\le N^C\)，\(Z\le N\)，则
\[
 \left|\sum_{p\le Z}\chi(p)p^{-1/2-it}\right|\ll L^C. \tag{2}
\]
在第一轮第 1.1 节的圆盘论证中，以 \(\rho=1/L\) 先用 Borel–Carathéodory 缩小 \(1/(4L)\) 的半径，得 \(|\log L(s,\chi)|\ll L^2\) 于 \(\Re s\ge 1/2+1/(2L)\)（仅需 \(\Re s\le2\)，更右用绝对收敛）。这是因为在外圆上 \(\log|L(s,\chi)|\ll L\)，中心点的对数有界。Cauchy 导数界给 \(|L'/L(s,\chi)|\ll L^3\) 于 \(\Re s\ge 1/2+1/L\)。非主特征无极点。对 \(-L'/L(s+it,\chi)\) 做高度 \(N^8\) 的 Perron 移线至后一直线，得到对所有 \(2\le y\le N\) 的 \(\sum_{n\le y}\Lambda(n)\chi(n)n^{-it}\ll \sqrt y L^4\)。截断用半整数，误差见第一轮第 1.1 节。去掉真素数幂后分部求和得 (2)。删去整除某个 \(b\le N^C\) 的素数最多多损 \(O(L)\)。

对主特征另使用第一轮给出的 GRH 逆 \(L\) 函数界。固定 \(\varepsilon>0\) 时，对任意上述模数（包括模一）、\(b\le N^C,\ Y'\le N\)，均有
\[
 \left|\sum_{v\le Y',\ (v,b)=1}\mu(v)\chi(v)v^{-1/2-it}\right|
 \ll_\varepsilon N^\varepsilon. \tag{3}
\]
用 \(1/L(s+1/2+it,\chi)\) 乘缺失的有限欧拉因子，Perron 线移至 \(\Re s=\varepsilon/3\) 即得。

### 2.2 混合大筛

若 \(K,V,U\ge1\)，有
\[
 \sum_{f\sim K}\sum_{\chi\bmod f}^{*}
 \int_{|t-t_0|\le V}
 \left|\sum_{n\sim U} c_n\chi(n)n^{-it}\right|^2dt
 \ll (K^2 V+U)\sum_n|c_n|^2 . \tag{4}
\]
星号指本原特征，\(f\sim K\) 指 \(K\le f<2K\)。把 \(n^{-it_0}\) 吸入系数。因 \(|\int_0^{1/V}e^{ity}\,dy|\gg 1/V\) 对 \(|t|\le V\) 成立，由实直线 Plancherel，左边至多是常数倍
\[
 V^2\int_{\mathbb R}\sum_{f\sim K}\sum_{\chi\bmod f}^{*}
 \left|\sum_{\log n\in[y,y+1/V],\ n\sim U}c_n\chi(n)\right|^2dy .
\]
在每个 \(y\) 处，整数区间长度 \(O(1+U/V)\)。第一轮第 2.1 节的本原特征大筛证明对平移过的短区间仍成立，因在加法多项式中去掉共同的最低频率不影响模长。各 \(n\) 被计入的 \(y\) 长度是 \(1/V\)，遂得 (4)。若原和是 \(n\le U\)，按二进区间拆开，至多损失 \(L^C\)。

### 2.3 从加法弧到 Mellin 均方

设 \(1\le b\le N,\ X=N/b,\ 1\le T\le 2\sqrt N\)，\(c_v\ll N^{O(1)}\) 支持于 \(v\le X\)。则
\[
 \left\|\sum_v c_v e(bv\alpha)\right\|_T
 \ll b^{-1/2}
 \left(\int_{|t|\le TL^2}
 \left|\sum_v c_v e^{v/X}v^{-1/2-it}\right|^2dt\right)^{1/2}
 +O(N^{-100}). \tag{5}
\]
证明时对 \(\exp(-x/X)e(bx\alpha)\) 作 \(\Re s=1/2\) 的 Mellin 反演。变到 \(y=\log(x/X)\) 后，把积分线移至 \(\Im y=\operatorname{sgn}(t)/(100T)\)，得到核的模 \(\ll\sqrt X\exp(-|t|/(100T))\)。这是因为旋转后实指数的衰减至少为 \(\exp(-e^{\Re y}/2)\)。截到 \(|t|\le TL^2\) 的误差小于任意负幂。对所得表达先把 \(\alpha\) 的平方积分放到实直线并用 Plancherel，得到 \(b^{-1}\) 倍的 \(x\) 积分，权为 \(\exp(-2x/X)\,dx/x\)。去掉指数后对 \(\log x\) 再用 Plancherel 即得 (5)。因 \(e^{v/X}\) 在所用范围上有界且总变差有界，可用分部求和与积分三角不等式删去它，只需后续估计对共同端点一致。

### 2.4 分离乘积条件的约定

对整数 \(1\le A_1,A_2\le N^{O(1)}\) 间的不等式，用比值 \(x=(A_2+1/2)/A_1\) 编码 \(A_1\le A_2\)，或用 \(x=A_1/(A_2+1/2)\) 编码 \(A_1>A_2\)。使用积分
\[
 1_{x>1}=\frac1{2\pi i}\int_{1/L-iN^{100}}^{1/L+iN^{100}}
 \frac{x^w}{w}\,dw+O\left(\frac{x^{1/L}}{N^{100}|\log x|}\right).
\]
下文整数均 \(\le N^4\)，故误差为 \(O(N^{-95})\)，联合所有下标求和仍可忽略。每个条件花费 \(O(L)\) 的积分绝对质量。出现的幂权在实部上模有界，由分部求和处理。此操作在估计均方时使用积分三角不等式，所有剩余系数与正在平均的本原特征及其导子无关。

## 3. 合数权的非主特征部分

设 \(1\le R\le\sqrt N,\ 1\le T\le 2\sqrt N,\ 4RT\le N\)，\(r\sim R\)。对 \(g=(n,r),\ k=r/g\) 做特征正交，得
\[
 \widehat F(a/r+\alpha)=
 \sum_{g\mid r}\frac1{\varphi(k)}
 \sum_{\chi\bmod k}\tau(\bar\chi)\chi(a)
 \sum_v F(gv)\chi(v)e(gv\alpha)
 =C_r(\alpha)+E_{r,a}(\alpha),\qquad (a,r)=1.
\]
这里 \(\tau(\chi)\) 是 Gauss 和，\(C_r\) 是各个 \(k\) 的主特征部分。若 \(f\) 是导子，\(k=fl\)，则 \(|\tau(\chi)|^2\le f\)。这是把诱导特征写为 \(\chi^*(n)1_{(n,l)=1}\) 后展开容斥，按模 \(f\) 收集，只有容斥因子为 \(l\) 的项可能非零，值为 \(\mu(l)\chi^*(l)\tau(\chi^*)\)。主特征时为 \(\mu(k)\)。在本节出现的 \(g\mid r\) 只有素因子全大于 \(z\) 的平方自由 \(g\) 能有贡献。其个数至多 \(2^{L/\log z}=L^{o(1)}\)，这里用到第一轮 \(z=N^{\delta/(4J)}\) 的具体取值。

**主特征。** \(C_r\) 与 \(a\) 无关。每个 \(g\) 的内和在长度 \(1/g\) 的一个周期上平方积分为 \(\le N L^C/g^2\)，因为 \(|F(n)|\le L\,2^{L/\log z}\)。每项再乘 \(1/\varphi(k)\ll L^C/k\)，得到
\[
 \|C_r\|_T\ll L^C\sqrt N/r. \tag{6}
\]

**非主特征。** 记 \(Y=\exp(\sqrt L)\)。我们将证明
\[
 \sum_{r\sim R}\sum_{a\bmod r}^{*}\|E_{r,a}\|_T^2
 \ll L^C(R^2T+N/Y). \tag{7}
\]
对 \(g\) 用 Cauchy，继而对既约 \(a\) 用特征正交。因 \(\varphi(r)/\varphi(k)\le g\)，结合 (5) 及 Gauss 和界，其左边至多为 \(L^C\) 倍的
\[
 \sum_{g\le 2R}\sum_{l\le 2R/g}\frac1l
 \sum_{\substack{f\sim R/(gl)\\ f>1}}\ 
 \sum_{\chi^*\bmod f}^{*}
 \int_{|t|\le TL^2}
 \left|\sum_v F(gv)1_{(v,l)=1}\chi^*(v)v^{-1/2-it}\right|^2dt, \tag{8}
\]
允许对各固定 \(g,l\) 在 \(v\) 上另有一个不依赖 \(f,\chi^*,t\) 的共同截断点，已用分部求和删去 \(e^{gv/N}\)。以下略去可忽略的截断误差。

固定 \(g,l\)，取 \(K\asymp R/(gl)\)。证明相应 \(f,\chi^*,t\) 均方为
\[
 \ll L^C(K^2T+N/(gY)). \tag{9}
\]
设 \(\mathcal E\) 为素因子均在 \((z,N/D]\) 的平方自由数集合，含 1。因 \(N/L^{400}>N/D\)，在所用 \(n\) 范围内 \(\mathcal E\) 自动排除了素数。非零项要求 \(g\in\mathcal E,\ v\in\mathcal E,\ (g,v)=1\)，且 \(v\ge N/(g L^{400})\)。因 \(g\le2\sqrt N\)，\(\log(gv)/\log v\ll1\) 且总变差有界，故可分部求和改用 \(\log v\)。用
\(\log v=\sum_{p\mid v}\log p\) 标记一个素数，写 \(v=pw\)，则当 \(p\nmid gw\) 时
\[
 H_D(gpw)=\sum_{d\mid gw}\mu(d)(1_{d\le D}-1_{pd\le D}).
\]
先把 \(p\nmid w\) 放宽。对新添的项仍用右侧权。误差系数只支在某个 \(p>z\) 满足 \(p^2\mid v\) 的数上，每个系数在乘 \(v^{-1/2-it}\) 前为 \(O(L^C)\)，由 \(g,w\in\mathcal E,\ (g,w)=1\) 及可能的 \(p\) 个数得到。故其加权平方和至多为
\[
 L^C\sum_{p>z}\sum_{v\le N/g,\ p^2\mid v}\frac1v\ll L^C/z .
\]
直接用 (4) 即能吸收。

余下用 2.4 分离 \(pw\) 的上下限及 \(pd\le D\)。固定其积分变量后，\(p\in(z,N/D]\) 的素数多项式带 \(p\nmid gl\)，由 (2) 其模为 \(O(L^C)\)，包括分部求和处理 \(\log p\) 和实部为 \(\pm1/L\) 的小幂。剩余 \(w\) 多项式长至多 \(N/(gz)\)，系数模至多 \(L^C/\sqrt w\)。这里 \(d\mid gw\) 的项数至多 \(2^{L/\log z}\)，其余条件只依赖于 \(w,g,l\)。用 (4) 得 (9)，因为 \(z\ge Y\)。在 (8) 中累加，\(\sum_{g,l}(gl)^{-2}/l\) 有界，\(\sum_{g,l\le N}(gl)^{-1}\ll L^2\)，故得 (7)。

## 4. 含任意逐模符号的等差数列均方

设 \(W_s(\alpha)=\sum_{m<N,\ m\equiv N\bmod s}B(m)e(m\alpha)\)。对 \(S\le2\sqrt N,\ T\le2\sqrt N\)，要证
\[
 \sum_{s\le S}\|W_s\|_T\ll_{\beta} L^C S\sqrt T+\sqrt N\exp(-c_\beta\sqrt L)
 \qquad(c_\beta>0). \tag{10}
\]
这一步使用反射侧的 \(\mu\) 符号。

### 4.1 特征分解

令 \(g=(s,N),\ k=s/g\)。把 \(m=qd\) 代入，因 \((q,N)=1\)，必须有 \(g\mid d\)。按第一轮第 2.2 节展开 \((q,d/g)=1\) 的容斥，写 \(q=hu,\ d=ghv\)，则
\[
 m=gh^2uv,\qquad h^2uv\equiv N/g\bmod k.
\]
这里 \(g,h\) 平方自由，\((h,N)=1,\ (u,hN)=1,\ (v,gh)=1\)。系数除仅依赖于 \(g,h\) 的符号外为 \(a_{hu}\mu(u)\mu(v)\)，并有 \(hu\le Q\)。若 \((h,k)>1\) 可删去该项。特征正交后对每个 \(\chi\bmod k\) 产生模至多 \(1/\varphi(k)\) 的系数。写 \(k=fl\)，由 \(\chi^*\bmod f\) 诱导，在 \(u,v\) 中再施加各自与 \(l\) 互素的条件。

用 (5) 及分部求和，积分多项式变成
\[
 D_{\chi^*}(t)=\sum_{\substack{uv\le X',\ hu\le Q\\(u,hNl)=1,\ (v,ghl)=1}}
 a_{hu}\mu(u)\mu(v)\chi^*(uv)(uv)^{-1/2-it},
 \qquad X'\le X=\frac{N}{gh^2}.
\]
共同端点 \(X'\) 可固定于每个 \(g,h,l\) 组内，因为分部求和的权 \(e^{uv/X}\) 与 \(f,\chi^*\) 无关。按 \(f\sim K,\ K\le S/(gl)\) 分段。用三角不等式，再对所有 \(O(K^2)\) 个本原特征取 Cauchy，由 \(1/\varphi(fl)\ll L^C/(Kl)\)，每个 \(g,h,l,K\) 对 (10) 左边贡献至多
\[
 \frac{L^C}{h\sqrt g\,l}
 \left(\sum_{f\sim K}\sum_{\chi^*\bmod f}^*
 \int_{|t|\le TL^2}|D_{\chi^*}(t)|^2dt\right)^{1/2}. \tag{11}
\]
只需保留 \(g\mid N,\ h\le\sqrt{N/g}\)，原有的 \((h,k)=1\)、\((k,N/g)=1\) 等特征外部限制可在均方上界中删去。

### 4.2 非主特征

取 \(\gamma=(1-\beta)/2>0,\ Y=\exp(\sqrt L)\)。当 \(f>1\) 时，证明 (11) 的括号开平方后至多
\[
 L^C\left(K\sqrt T+
 \sqrt X\,e^{-c_\beta\sqrt L}+N^{(\beta+\gamma)/2}\right). \tag{12}
\]
先处理 \(v\le N^\gamma\)。此时 \(uv\le QN^\gamma\)，合并系数在乘 \((uv)^{-1/2-it}\) 前至多为 \(\tau(uv)\)，加权平方和为 \(O(L^C)\)，由 (4) 得所需界。

再处理 \(v>N^\gamma\) 而 \(P^+(v)\le Y\) 的项。对 \(j=uv\) 合并后的系数，按 \(\tau(j)\) 个可能分拆作 Cauchy，使用 \(\tau(uv)\le\tau(u)\tau(v)\)。加权平方和至多
\[
 \left(\sum_{u\le Q}\frac{\tau(u)}u\right)
 \left(\sum_{\substack{v>N^\gamma\\P^+(v)\le Y}}\frac{\tau(v)}v\right)
 \ll L^C e^{-\gamma\sqrt L}.
\]
最后一步用 \(a=1/\log Y\) 及
\[
 N^{-\gamma a}\prod_{p\le Y}(1-p^{-1+a})^{-2}
 \ll e^{-\gamma\sqrt L}L^C .
\]
因为 \(p^a\le e\) 且 \(\sum_{p\le Y}1/p\ll\log L\)，后者见第一轮第 6.3 节。再用 (4)。

最后处理 \(p=P^+(v)>Y,\ v=pw\)。按 \(P^+(1)=1\) 约定，平方自由约束及符号等价于 \(p>P^+(w),\ \mu(v)=-\mu(w)\)，零系数自动忽略。还要求 \(p\nmid ghl\)。用 2.4 分离 \(puw\le X'\)、\(pw>N^\gamma\) 及 \(p>P^+(w)\)。最后两者分别使用 \(pw/(\lfloor N^\gamma\rfloor+1/2)\) 和 \(p/(P^+(w)+1/2)\)，所以 \(p\) 只受幂权扭曲。对固定积分变量，素数和由 (2) 为 \(O(L^C)\)。其余 \(uw\le X/Y\)，系数在乘 \((uw)^{-1/2-it}\) 前为 \(O(\tau(uw))\)，再用 (4) 得 (12)，可取 \(c_\beta=\gamma/3\)。

### 4.3 主特征与求和

当 \(f=1\) 时，单独用 2.4 分离 \(uv\le X'\)，对 \(v\) 多项式应用 (3)（若多出 \(v^{-1/L}\) 可分部求和），对 \(u\le Q/h\) 应用 (4) 的模一情形。故 (11) 的括号开平方后至多
\[
 \ll_\varepsilon N^\varepsilon(\sqrt T+\sqrt Q).
\]
合计 \(g\mid N,\ h,l,K\) 后，主特征项及 (12) 的 \(N^{(\beta+\gamma)/2}\) 项具有幂次节省，即为 \(O_\beta(N^{1/2-c'_\beta})\)。这里用到 \(\sum_{g\mid N}g^{-1/2}\le\tau(N)=N^{o(1)}\)，并在固定 \(\beta\) 后取足够小的 \(\varepsilon\)。其余两项，分别用
\[
 \sum_{K\le S/(gl)}K\ll S/(gl)\quad\text{（二进求和）},\qquad
 \frac{\sqrt X}{h\sqrt g\,l}=\frac{\sqrt N}{gh^2l}.
\]
\(\sum_g g^{-3/2}\) 有界，\(\sum_{g\le N}1/g\ll L\)，故仅损固定对数幂。略减 \(c_\beta\) 后得到 (10)。

## 5. 合并

对分母 \(R\le r<2R\) 的区间取 \(T=2\sqrt N/R\)。只保留 \(r\le \sqrt N/L^H\)，对充分大的 \(N\) 视 \(H>0\) 固定。这些弧在所有分母间两两不交，因为不同既约分数的距离至少为 \(1/(rr')\)，而半径和为 \(2(r+r')/(rr'\sqrt N)\)。由 (7)、整体 Cauchy 以及 \(\int_0^1|\widehat B|^2\ll NL^C\)，非主特征部分的积分至多为
\[
 \ll L^C\left(\sqrt N R\sqrt T+N/\sqrt Y\right).
\]
主特征部分先在每个分母上把既约分子加完，用
\[
 \sum_{a\bmod r}^{*}e(-Na/r)\widehat B(a/r+\alpha)
 =\sum_{s\mid r}s\mu(r/s)W_s(\alpha),
\]
这来自既约指示函数的容斥。由 (6)、(10)，该部分至多为
\[
 L^C\sqrt N\sum_{r\sim R}\frac1r\sum_{s\mid r}s\|W_s\|_T
 \ll L^C\sqrt N\sum_{s\le2R}\|W_s\|_T
 \ll L^C\left(\sqrt N R\sqrt T+N e^{-c_\beta\sqrt L}\right).
\]
对二进区间求和后，因 \(R\sqrt T\ll \sqrt N L^{-H/2}\)，上界为 \(O_\beta(N L^{C-H/2})\) 加任意对数精度误差。取 \(a_q\) 为各模数积分的共轭符号乘 \(\log q/L\)，取 \(H>2(A+C+2)\)，便得 (1)。

**断点的量级。** 若把同一证明直接用于 \(R\asymp\sqrt N,T\asymp1\) 的区间，(7) 大筛的 \(R^2T\) 达到 \(N\)，(10) 中的 \(R\sqrt T\) 达到 \(\sqrt N\)，所以该界没有给出低于 \(N\) 的精度。全圆的逐模绝对值仍需证明。

## 6. 更宽的有理弧与高分母窗内的局部排除

以下也可取 \(H\) 更大，仍只依赖所求对数精度。定理 (1) 对如下更大的并集依然成立（\(C_0>0\) 任意固定）：
\[
 \mathfrak M^+(H)=\mathfrak M(H)
 \ \cup\
 \bigcup_{\substack{r\le N^{C_0}\\a\bmod r,\ (a,r)=1}}
 \left\{\theta:\|\theta-a/r\|\le\frac1{r^2L^{4H}}\right\}. \tag{13}
\]
其实对任意可测子集 \(Z\subseteq\mathfrak M^+(H)\setminus\mathfrak M(H)\) 都有
\[
 \int_Z|\widehat F(\theta)|^2\,d\theta\ll N L^{C-H}. \tag{14}
\]
这时用 Cauchy 与 \(\widehat B\) 的全域平方积分即可。新增弧允许任意重叠。

### 6.1 频率不靠近零时，主特征的能量

固定 \(r\sim R\le\sqrt N,\ g\mid r,\ k=r/g,\ X=N/g\)。令 \(L^{420}\le T\le N\) 且 \(4RT\le N\)，记 \(J_T=\{\alpha:T/N\le|\alpha|\le2T/N\}\)。若 \(g\notin\mathcal E\)，以下内和为零。否则要证
\[
 \int_{J_T}
 \left|\sum_{(v,k)=1}F(gv)e(gv\alpha)\right|^2d\alpha
 \ll\frac{L^C}{g}\left(T+\frac X Y+\frac X T\right). \tag{15}
\]
其中 \(Y=\exp(\sqrt L)\)。这里 \(v\) 处于 \(X/L^{400}<v<X\)，允许作如下带限 Mellin 变换：将右端括号替换为
\[
 \int_{T/L^{410}\le|t|\le TL^4}
 \left|\sum_{(v,k)=1}F(gv)v^{-1/2-it}\right|^2dt
\]
并允许 \(O(N^{-100})\) 误差，就得到 (5) 的一个变形。

为验证该变形，取 \(j_0=\lfloor L\rfloor\)。在 \(y=\log(x/X)\) 变量上，取 \([-400\log L-1/4,1/4]\) 的指示函数与 \(2j_0\) 个 \([-1/(20j_0),1/(20j_0)]\) 上的均匀概率密度卷积，得 \(w(y)\)。它在所需区间为一，支于 \([-400\log L-1,1]\)，且 \(0\le w\le1,\ |w^{(j)}|\le(CL)^j\) 对 \(j\le j_0\) 成立（每次让一个均匀密度求导，总变差至多 \(20j_0\)）。对 \(w(\log(x/X))e(gx\alpha)\) 作 Mellin 反演。变换核除 \(X^{1/2+it}\) 外是振幅 \(u=w(y)e^{y/2}\) 及相位 \(\Phi=2\pi N\alpha e^y+ty\) 的积分。当 \(|t|<T/L^{410}\) 时，固定小复圆盘上 \(|\Phi'|\gg T/L^{400}\)；当 \(|t|>TL^4\) 时则 \(|\Phi'|\gg |t|\)。分别记该下界为常数倍 \(M\)。由 Cauchy 估计，\(|(1/\Phi')^{(j)}|\ll j! C^j/M\)。令 \(u_0=u,\ u_{j+1}=(u_j/\Phi')'\)，按 Leibniz 公式归纳得
\[
 \|u_j^{(b)}\|_\infty
 \ll (CL)^{b+j}(b+j)!(C'/M)^j,\qquad b+j\le j_0.
\]
归纳时取 \(C\) 大于前一导数估计中的常数两倍，乘积求导产生的级数由几何级数控制。故 \(j_0\) 次分部求和后的积分模为 \(O((1+\log L)(C''L^2/M)^{j_0})\)，两端积分均可忽略。保留中段后照 (5) 的两次 Plancherel 即得变形。

仍按第 3 节标记一个 \(p\mid v\)，只需把非主特征素数和改成主特征。处理 \(p\mid w\) 的额外项时，或直接对它用周期 \(1/g\) 的 Parseval，或对上述截出的 \(t\) 区间用 (4) 的模一情形，得到所需 \(L^C(T+X/Y)\) 界。对其余项把 \(p\) 分到二进区间 \(p\sim P\)，\(P\ge z/2\)。设分离乘积条件引入的频率总偏移为 \(\lambda\)，它是固定个积分变量的带符号和。由 2.1 的主特征对应证明，对 \(|u|\le N^{O(1)}\) 有
\[
 \left|\sum_{\substack{p\sim P\\p\nmid gk}}p^{-1/2-iu}\right|
 \ll L^C\left(1+\frac{\sqrt P}{1+|u|}\right).
\]
确实对 \(-\zeta'/\zeta(s+iu)\) 移线时只有 \(s=1-iu\) 的极点，多出的项为 \(x^{1-iu}/(1-iu)\)；积分高度取 \(N^8(1+|u|)\) 以避开极点。分部求和、区间截断及实部小幂均保持此界。

因此素数因子可由 \(L^C(1+\sqrt P/(1+|t+\lambda|))\) 控制。对其中的 1，余下长度 \(O(X/P)\) 的多项式用 (4) 的模一情形，得到平方积分 \(O(L^C(T+X/P))\)，再按积分三角不等式处理分离参数。对第二项，余下多项式直接用 \(O(L^C\sqrt{X/P})\)。每个分离参数的绝对积分权不超过 \(O(L/(1+|\lambda_i|))\)，且 \(|\lambda_i|\le N^{100}\)。由
\[
 \int_{-N^{100}}^{N^{100}}
 \frac{du}{(1+|u|)(1+|t-u|)}
 \ll\frac{L}{1+|t|}\qquad (|t|\le N^{O(1)})
\]
反复积分，得这一项逐点不超过 \(L^C\sqrt X/(1+|t|)\)。在 \(|t|\ge T/L^{410}\) 上平方积分至多 \(L^CX/T\)。合计并代入带限变换得 (15)。

### 6.2 证明 (14)

对 \(r\le \sqrt N/L^H\) 的新增区域，必有 \(2/(r\sqrt N)<|\alpha|\le1/(r^2L^{4H})\)。按 \(r\sim R\) 和 \(T\le N|\alpha|\le 2T\) 作二进分组，可取 \(T\gg L^H\)，\(R^2T\le N/L^{4H}\)。只需 \(H>421\)。式 (7) 对这里的 \(2T\) 仍成立，因为 (5)、(7) 的证明仅需 \(T\) 为 \(N\) 的固定次幂以内，第 3 节的 \(g,k\) 条件也满足。用 (15) 及 \(|\mu(k)/\varphi(k)|\ll L^C g/r\)，对 \(g\) 作 Cauchy 并对 \(r,a\) 求和得
\[
 \sum_{r\sim R}\sum_{a\bmod r}^*
 \int_{J_T}|C_r(\alpha)|^2\,d\alpha
 \ll L^C\left(RT+N/Y+N/T\right).
\]
两种特征部分相加，得到 \(O(NL^{C-H})\)，二进分组的对数损失已吸收。

对 \(r>\sqrt N/L^H\) 的新增区域，不必使用特征。对每个固定 \(\alpha\)，在 \(r\sim R\) 的既约分数上用第一轮第 2.1 节的加法大筛，平方和至多 \(O((R^2+N)NL^C)\)。积分长度至多 \(2/(R^2L^{4H})\)，每个二进区间的贡献为 \(O(NL^{C-2H})\)。累加即证 (14)。

因此 (B) 中可以再排除所有分母至 \(N^{C_0}\) 的特别好有理逼近。即便如此，(13) 的测度上界仍仅为 \(O_{C_0}(L^{-H}+L^{1-4H})\)，剩余次弧并未解决。
