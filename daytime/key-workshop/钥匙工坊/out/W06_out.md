# W06｜固定 \(n\) 的反例会传播到哪些较小偶数？

**研究结论：在 GRH 下，得到了一条逐点的反例传播定理、一条可通向本体的候选不等式，以及一个否定了弱版本思路的数值检验。尚未证明候选不等式，未解决强哥德巴赫猜想。**

本次创建的全部文件如下。

- [结果.md](./结果.md) — 完整研究报告。
- [check.py](./check.py) — 可复现的数值检验脚本。

---

## 一句话钥匙

先剔除与 \(n\) 不互素的补数，再把每个粗合数 \(m=n-p\) 按最小素因子 \(q\) 唯一送往 \(t=p+q<n\)。若 \(n\) 无表示，许多 \(t\equiv n\bmod 2q\) 上指定加数的加权出现次数必须合计超额。

## 一、到本体的完整链条

**[已知，按简报]** 取 GRH 和 \(4\cdot10^{18}\) 以下含端点的验证。

以下 \(n\) 为更大的偶数，\(X\le n<2X\)，\(X\) 为二的幂，令

\[
L=\log X,\qquad \ell=\log(2X),\qquad
H=\lceil L^3\rceil.
\]

筛限 \(z\) 通常取 \(Z=\lfloor\exp(L^{1/3})\rfloor\)，显式回退规则见下。记

\[
 A(p)=1_{\mathbb P}(p)\log p,
\]

\[
 B=\{1<m<n:(m,n)=1,\ P^-(m)>z\},
\]

\[
 K=\prod_{r\mid n}\frac r{r-1}
 \prod_{\substack{r\le z\\r\nmid n}}
 \left(1-\frac1{(r-1)^2}\right),
\]

\[
 y_m=\log m\left(\frac{A(n-m)}K-1\right).
\]

乘积按素数，\(P^-\) 是最小素因子。

\(K\ge1\)，因为 2 给出因子 2，其余损失用

\[
\prod_{i\ge2}(1-i^{-2})=1/2
\]

下界。

这里实质地用到了 \(n\) 的算术。当 \(r\mid n\) 时，两端禁同一余类；当 \(r\nmid n\) 时，两端禁两个不同余类。

### 1. 总量校准

**[本文推导]** 令

\[
T=\sum_{m\in B}y_m,\qquad
M=\sum_{m\in B\cap\mathbb P}\log m.
\]

有

\[
\boxed{|T|\le n/8,\qquad M>.99n.}\tag{1}
\]

取 \(k=\lfloor L/(4\log Z)\rfloor\)。若

\[
2\ell(1+\log Z)^k/k!+
32\ell^3X^{-1/4}>1/8
\]

则改取 \(z=7\) 并完全容斥，否则取 \(z=Z\)。

由 \(k\sim L^{2/3}/4\)，最终无需回退。

**[已知]** 由 [Ernvall-Hytönen–Palojärvi，定理 3](https://arxiv.org/pdf/2003.01925#page=3)，对 \(d\le X^{1/4}\)、既约类、\(u\le n\)，可用

\[
\left|\theta(u;d,a)-\frac{u}{\varphi(d)}\right|
\le10\sqrt n\,\ell^2.
\]

核算时 \(u<\sqrt n\) 用平凡界，否则代入

\[
\ell>42,\quad\log d\le\ell/4,\quad
\log u\ge(\ell-\log2)/2.
\]

素数幂至多损失 \(\sqrt n\,\ell\)，模 1、2 由模 3 两类补小素数得到。删去 \(m\le z\) 的素数及 \(m\mid n\) 的素数即得 \(M\) 界。

对于 \(m\le v<n\)，先去掉对数权 \(\log m\)。

- 在 \(A(n-m)\) 一边筛 \(r\le z,r\nmid n\)。每个平方自由积 \(d\) 对应 \(p\equiv n\bmod d\)，密度 \(1/\varphi(d)\)。再去掉 \(p\mid n\) 至多损失 \(\log n\)。
- 在计数一边先保留 \((m,n)=1\)，再筛同一批 \(r\)。每项主项为 \(v\varphi(n)/(nd)\)，误差至多 \(2^{\omega(n)}\le2\sqrt n\)。

两完整密度之比恰为 \(K\)。

用相邻 \(k-1,k\) 阶 Bonferroni 夹逼，各密度余项至多

\[
\frac{(1+\log Z)^k}{k!},
\]

因为

\[
\sum_{r\le Z}\frac1{r-1}\le1+\log Z.
\]

每次至多 \(X^{1/4}\) 个不同的 \(d\)。

写

\[
\log m=\int_1^m\frac{du}{u}
\]

直接对后缀区间估计，素数端用两次端点界。模数求和、删除素因子和端点取整合计用每项 \(32\sqrt n\,\ell^2\) 即足够。

回退时至多 8 项，误差比至多

\[
256\ell^3/\sqrt X<1/8.
\]

由此得到 (1)。

### 2. 反例传播定理

**[本文推导]** 设

\[
 C_q=\{m\in B:m\text{ 为合数},P^-(m)=q\},
 \qquad d_q=\sum_{m\in C_q}y_m.
\]

有恒等式

\[
\begin{aligned}
G(n)
&=\sum_{m\in B\cap\mathbb P}
\log m\,A(n-m)/K\\
&=M+T-\sum_qd_q.
\end{aligned}\tag{2}
\]

若 \(n\) 无表示，则

\[
\sum_qd_q>.865n.
\]

仅保留 \(d_q>|C_q|\) 的组，仍有 \(>.365n\) 的超额，因为 \(|B|\le n/2\)。

每组至多贡献 \(n\ell^2/q\)，故至少有

\[
\boxed{.365z/\ell^2}
\]

个这样的不同 \(q\nmid n\)。

更强地，对全部合数组，包括负贡献，写

\[
m=qa,\qquad a\ge q,\qquad P^-(a)\ge q,
\]

送到

\[
\boxed{t=n-(a-1)q=p+q,\qquad p=n-qa.}
\]

令 \(F_n(t)\) 为落到 \(t\) 的全部 \(y_m\) 之和。

总有 \(t\equiv n\bmod 2q\)，正项必给出素数对。给定 \(t,q\) 可反解 \(a,p\)，每个 \(t\) 最多有 \(\ell/\log z\) 个可能的 \(q\mid n-t\)。

所以

\[
F_n(t)\le\frac{\ell^3}{\log z}.
\]

由 \(\sum_t F_n(t)>.865n\)，且至多有 \(n/2\) 个偶数，得到

\[
\boxed{
\#\{t<n:F_n(t)>1\}>
.365\,\frac{n\log z}{\ell^3}.
}
\]

**这就是本次得到的传播结论。**

传播的是指定加数相对该权重基准的超额。不能由此推出这些 \(t\) 也无表示，或者各自的总表示数异常。

### 3. 通向本体的候选不等式

**[猜测，最脆弱的一环]**

按 \(q\bmod H=j\) 合并 \(C_q\) 为 \(B_j\)，置

\[
D_j=\sum_{m\in B_j}y_m.
\]

空组略去。待证对每个上述 \(n\)

\[
\boxed{
E(n)=\sum_j\frac{D_j^2}{|B_j|}\le n.
}\tag{3}
\]

由 Cauchy，

\[
\left|\sum_jD_j\right|
\le
\sqrt{\sum_j|B_j|}\sqrt{E(n)}
\le\frac n{\sqrt2}.
\]

故 (1)–(3) 给出

\[
G(n)>
\left(.99-.125-\frac1{\sqrt2}\right)n
>.157n.
\]

接上已验证有限段即足够。

仅从 (2) 的正性推不回 (3)，因为总和不控制组间波动。

**必须警惕一个潜在的循环论证。** \(E\) 含有投影

\[
\frac{(\sum_jD_j)^2}{\sum_j|B_j|}.
\]

只估去均值方差会漏掉全部关键困难。

可攻的具体对象是各组展开后的非对角和

\[
\sum_j\frac1{|B_j|}
\sum_{\substack{m,m'\in B_j\\m\ne m'}}
y_my_{m'}.
\]

对角项至多 \(H\ell^4\)。这仍是逐点相关性问题。

## 二、奇偶性信息从哪里来

在 \(B\) 上有逐点分解

\[
\boxed{
1_{\mathbb P}(m)=1-\sum_j1_{B_j}(m).
}
\]

所有不可约元的权恰为 1。

这个事实只负责闭合 (2)。尚缺的消去来自 (3) 中同组两次反射的带符号乘积。不能用 Type I 计数或假定两端独立替代。

## 三、三个模型在哪一步断裂

### U 模型

对素数支撑的权 \(u\)，把 \(A\) 换为 \(u\log\)，右端素数也乘 \(u(m)\)。

记 \(P=B\cap\mathbb P\)，则 (2) 中 \(M\) 换为

\[
M_u=\sum_{m\in P}u(m)\log m,
\]

还必须从右式减去 \(D_*\)，并相应扩充二次矩

\[
D_*=\sum_{m\in P}(1-u(m))y_m(u),
\]

\[
E_{\rm full}=E(u)+\frac{D_*^2}{|P|}.
\]

对 \(u=2\,1_U\)，简报的区间和余类误差经分部求和给

\[
M_u=n+o(n),
\]

且

\[
\sum_{m\in B}(y_m(u)-y_m)=o(n).
\]

后者用相同两阶容斥，至多 \(X^{1/4}\) 项，密度尾乘 \(\ell\) 趋零。

故 \(G_u=0\) 强迫

\[
\boxed{E_{\rm full}>n}
\]

对充分大的 \(n\) 成立。

漏掉星号组就错误地使用了 (2)。

### Selberg 假素数 \(1+\lambda\)

在每个素数上权为零，\(M_u=0\)，合数上又可能为 2。逐点分解和 (1) 的素数主项都失效。

### 反射权

只在左端乘

\[
1-\lambda(p)\lambda(n-p),
\]

右端仍取真素数。此时 \(G=0\)，强迫 (1) 的总量界或 (3) 失效。

若只抹掉素数对，合数组完全不变，损失全进 \(T\)。

这也核实了简报所给提示的适用范围。

## 四、阳性对照

**[本文推导，GRH]** 同一分组可证

\[
\boxed{
\sum_{\substack{X\le n<2X\\2\mid n}}E(n)=o(X^2).
}
\]

因而重现几乎所有偶数有表示的已知结果。

令

\[
R=\lfloor z^{1/10}\rfloor,
\qquad
c_r(h)=\sum_{a\bmod r}^{*}e^{2\pi iah/r},
\]

\[
V=\sum_{r\le R}\frac{\mu(r)c_r}{\varphi(r)}.
\]

将 \(A,V\) 限于 \([1,2X]\)。

由 [Zaccagnini 讲义引理 7.1 所列 Goldston 界](https://people.dmi.unipr.it/alessandro.zaccagnini/psfiles/didattica/circle.pdf#page=17)，

\[
\|\widehat{A-V}\|_\infty
\ll X^{3/4}\ell^2+X/\sqrt R+R^2\sqrt X.
\]

确实，取 Dirichlet 逼近

\[
\alpha=a/b+\beta,\quad
b\le Q=\lfloor\sqrt X\rfloor,\quad
|\beta|\le1/(bQ).
\]

引理误差为

\[
O\left(\sqrt{bX}\ell
(\ell+\sqrt{X|\beta|})\right).
\]

主频 \(b\le R\) 时抵消，否则用 \(\varphi(b)\gg\sqrt b\)。其余频率距离至少 \(1/(2bR)\)，逐个分母用系数绝对值和 1。

暂去掉 \((m,n)=1\)，仅增加 \(O(X\ell/z)\) 个粗数。各组用固定到 \(2X\) 的合数指标乘 \(\log m\) 卷积。Parseval 再 Cauchy 给换 \(A\) 为 \(V\) 的总绝对误差至多

\[
O\big(HX\ell\|\widehat{A-V}\|_\infty\big).
\]

对 \(V\) 项写 \(m=b'P_0\)，其中 \(P_0\) 为最大素因子。

因为 \(b'>1\)，组别已经由 \(b'\) 固定，\(P_0\) 在区间内且大于 \(z\)。

模 \(r\le R\) 的单位类平均把

\[
c_r(n-b'P_0)
\]

换成

\[
\frac{\mu(r)c_r(n)}{\varphi(r)}.
\]

由上述等差数列定理及对 \(\log(b'P_0)/\log P_0\) 分部求和，每个 \(b',r\) 含外系数的误差为

\[
\ll r\sqrt{2X/b'}\,\ell^3.
\]

求和到 \(b'\le2X/z\)，每个 \(n\) 各组合计

\[
\ll R^2X\ell^3/\sqrt z.
\]

所得系数

\[
\sum_{r\le R}
\frac{\mu^2(r)c_r(n)}{\varphi(r)^2}
\]

延至无穷后与 \(K\) 相差 \(O(K/z)\)，由逐素因子相乘得到。

截尾绝对值对 \(n\) 平均为 \(O(R^{-1/2})\)，因为

\[
|c_r(n)|\le\sum_{d\mid(r,n)}d
\]

平均为 \(O(\tau(r))\)，且

\[
\sum_r\frac{\sqrt r\,\tau(r)}{\varphi(r)^2}
<\infty
\]

由欧拉积即得。

最终

\[
E(n)\le\ell^2\sum_j|D_j|.
\]

而 \(z\) 最终快于任意对数幂，故得所述平均界。

这里用到的仍是圆法，增加的是对按最小素因子分组的绝对偏差同时控制。

**这一结果仍允许孤立例外存在。**

## 五、首个检验与自检

已经实际运行 `check.py`。

固定 \(z=7\)，每档取 \(X+2i\)（\(0\le i<64\)），另取不小于 \(X\) 的首个 210、2310 倍数。随机种子为 601。

成功信号为真素数 \(E/n\le1\) 且避和半集的完整量超过 1，反向为失败信号。

随机半集独立二选一并加倍。避和版仅将和为 \(n\) 的每对改成恰留一端，删去自配点。未声称这一数值模型满足 U 的全模误差。

### 数值结果

| \(X\) | 未作互素修正的真素数最大 \(E/n\) | 修正后最大 | 随机半集完整量中位数 | 避和完整量最小值 |
|---|---:|---:|---:|---:|
| \(2^{16}\) | 3.739 | 0.382 | 0.607 | 9.034 |
| \(2^{18}\) | 5.770 | 0.267 | 0.486 | 10.298 |
| \(2^{20}\) | 6.061 | 0.204 | 0.339 | 11.698 |
| \(2^{22}\) | 7.356 | 0.162 | 0.243 | 13.218 |

完整量均除以 \(n\)。

未修正版可用 `--uncorrected` 复现，同时去掉 \(K\) 中 \(r\mid n,r>7\) 的因子。

其失败有算术原因。当 \(q\mid n\) 时，整组 \(n-m\) 都是 \(q\) 的倍数。

**这里 \(n\) 的素因子信息确实改变了检验结果。** 修正后，264 个样本的真素数统计量全部低于候选阈值。

两种半集的合数组统计在全部 264 次逐项相同。说明只观察这些合数补数，无法识别针对当前 \(n\) 的作弊。

### 反向检验失败

全部有表示的样本中，

\[
\frac{\#\{t:F_n(t)>1\}}
{.365\,n\log z/\ell^3}
\]

最小值也达到 **35.55**。

故单纯出现大量偏高的较小目标，在正常样本中也非常常见。仅凭传播到多少个目标，无法得到矛盾，必须保留正负抵消。

### 自检

- **U**：遗漏的不可约元产生 \(D_*\)，完整二次矩必突破阈值。
- **\(1+\lambda\)**：不可约元权全部为零，素数主项消失。
- **反射权**：总量界与分组偏差界不能同时成立。
- **已知死路**：没有将平均结果升级成逐点结果，没有假设反射独立性，没有使用额外零点统计假设。
- **尚未解决的核心**：逐点不等式 (3)，尤其是其中总偏差方向的控制。

## 覆盖说明

本地只读指定两份简报和本次产物，没有读取其他任务书或其他研究稿件。

实际打开并核对了以下原文。

1. [Ernvall-Hytönen 与 Palojärvi，Explicit Bound for the Number of Primes in Arithmetic Progressions Assuming the Generalized Riemann Hypothesis](https://arxiv.org/pdf/2003.01925)，定理 3。
2. [Zaccagnini，Additive Problems with Prime Variables](https://people.dmi.unipr.it/alessandro.zaccagnini/psfiles/didattica/circle.pdf#page=17)，引理 7.1。

没有打开 Goldston 原论文。有限验证和 U 定理按简报接受，未独立核验原始资料。没有使用凭记忆引用的研究定理。

**最终判断：保留这把候选钥匙，但不能认定为本体突破。** 本次最有价值的结果是精确的反例传播恒等式、互素修正的必要性，以及对“只数传播目标就足以排除反例”这一弱思路的数值否定。