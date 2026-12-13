# Ji-Lab｜Möbius 扭曲素数分布估计研究报告

## 一、结论

**本轮未闭合。**

在任务书允许的 Dirichlet GRH 下，我没有证明存在固定的 \(\beta>1/2\)，使得对每个充分大的偶数 \(N\) 都有

\[
T(N)=
\sum_{\substack{2\le q\le N^\beta\\(q,N)=1}}
\log q
\left|
\sum_{\substack{n<N\\n\equiv N\pmod q}}
\Lambda(n)\mu(N-n)
\right|=o(N).
\]

也没有发现反例。

本轮得到了以下五项可独立检查的部分结果。

| 部分结果 | 状态 |
|---|---|
| 任意模数符号下，短除数权一直到接近平方根的幂次节省 | 已证，使用 GRH |
| 将原目标等价归约为平方自由合数上的均衡相关和 | 已证，使用 GRH |
| 将小模数部分无额外对数损失地归约到较大模数 | 已证，使用 GRH |
| 独立处理移动端点，得到原目标与 Goldbach 渐近误差之间的恒等式 | 已证，使用 GRH |
| 证明短除数近似后逐项取绝对值的方法存在定量下界障碍 | 已证，使用 GRH |
| 均衡相关和在逐模绝对值下的充分消去 | **断点** |

所有这些结果都针对逐个 \(N\)，没有对 \(N\) 取平均，也没有引入偶数的例外集。

完整推导保存在 [HLB_report.md](./HLB_report.md)。

---

## 二、证明链

记

\[
L=\log N,\qquad Q=N^\beta,
\]

其中 \(1/2<\beta<1\) 固定。定义

\[
S_q(f)=
\sum_{\substack{n<N\\q\mid N-n}}f(n)\mu(N-n),
\]

以及

\[
\mathcal T(f)=
\sum_{\substack{2\le q\le Q\\(q,N)=1}}
\log q\,|S_q(f)|.
\]

原目标即 \(\mathcal T(\Lambda)=o(N)\)。

### 1. GRH 下的 Möbius 特征和估计

**状态：已证，使用题设 GRH。**

对任意固定 \(\varepsilon>0\)，任意模数为 \(N^{O(1)}\) 的 Dirichlet 特征 \(\chi\)，任意 \(w\le N^{O(1)}\) 和 \(1\le Y\le N\)，有

\[
\sum_{\substack{v\le Y\\(v,w)=1}}
\mu(v)\chi(v)
\ll_\varepsilon N^\varepsilon\sqrt Y.
\]

证明使用 GRH 下 \(1/L(s,\chi)\) 在固定右半平面 \(\Re s>1/2\) 内的次幂界，以及截断 Perron 积分移线。

额外互素限制只产生有限欧拉因子

\[
\prod_{p\mid w}(1-\chi(p)p^{-s})^{-1},
\]

其模在所用范围内为 \(N^{o(1)}\)。

报告第 1.1 节给出了推导。模一情形另核对了 [Soundararajan，Partial sums of the Möbius function，首页式 (1)](https://arxiv.org/pdf/0705.0723#page=1)。

### 2. 任意符号下的短除数估计

**状态：已证，使用 GRH。**

本轮的第一个主要估计如下。

对任意 \(|a_q|\le1\)，允许每个 \(q\) 各自选择整数截断点 \(0\le Y_q<N\)，则

\[
\boxed{
\sum_{r\le R}
\left|
\sum_{\substack{
q\le Q,\ (q,N)=1\\
qd\le Y_q\\
qd\equiv N\pmod r
}}
a_q\mu(qd)
\right|
\ll_\varepsilon
N^{1/2+\varepsilon}(R+\sqrt Q).
}
\tag{1}
\]

其中 \(R\le N\)。

**证明要点**

固定 \(r\)，写

\[
g=(r,N),\qquad r=gm.
\]

由于 \((q,N)=1\)，同余条件迫使 \(g\mid d\)。

写 \(d=gd'\)，展开 \((q,d')=1\) 的 Möbius 容斥，再令

\[
q=hu,\qquad d'=hv.
\]

剩余同余条件成为

\[
h^2uv\equiv N/g\pmod m.
\]

对 \(v\) 使用特征正交及第 1 步的 Perron 移线。对 \(u\) 使用下列特征均值估计：

\[
\sum_{m\le M}\frac1{\varphi(m)}
\sum_{\chi\bmod m}
\left|\sum_{u\sim U}b_u\chi(u)\right|
\ll N^{o(1)}\sqrt U(M+\sqrt U),
\]

其中 \(|b_u|\le1\)。

报告第 2.1 节从既约分数间距、Gauss 和及 Parseval 推导了此式，同时处理了非本原特征。

每个 \(g,h,U\) 块的贡献为

\[
\ll
\frac{N^{1/2+\varepsilon}}{h\sqrt g}
\left(\frac Rg+\sqrt{\frac Qh}\right).
\]

对 \(g\mid N\)、\(h\) 及二进区间求和，得到式 (1)。

### 3. 消去所有短除数型权

**状态：已证，使用 GRH。**

设

\[
F(n)=\sum_{\substack{r\mid n\\r\le R}}b_r,
\qquad |b_r|\le N^{o(1)}.
\]

利用式 (1)，对偶化原来的逐模绝对值，再对 \(\log n\) 分部求和，可以得到

\[
\boxed{
\mathcal T(F),\quad \mathcal T(F\log)
\ll_\varepsilon N^{1/2+\varepsilon}(R+\sqrt Q).
}
\tag{2}
\]

特别地，当

\[
R\le N^{1/2-\kappa},
\qquad \kappa>0
\]

时，对任意固定 \(\beta<1\) 都有幂次节省。

例如取

\[
\beta=\frac35,\qquad R=N^{9/20},
\]

便有

\[
\mathcal T(F\log)
\ll_\varepsilon N^{19/20+\varepsilon}.
\]

这一步保留了任务要求的原始 \(\mu(N-n)\)、逐模绝对值及外层 \(\log q\)。

但它尚未覆盖完整的 \(\Lambda(n)\)。

### 4. 将剩余任务限制到粗糙平方自由合数

**状态：已证，使用 GRH。**

任选固定

\[
0<\delta<\frac16,
\]

设

\[
D=N^{1/2-\delta},
\]

\[
J=\left\lceil
1000\frac{\log\log N}{\log\log\log N}
\right\rceil,
\qquad z=N^{\delta/(4J)}.
\]

定义

\[
H_D(n)=\sum_{\substack{a\mid n\\a\le D}}\mu(a),
\qquad
R_z(n)=1_{P^-(n)>z},
\]

其中 \(P^-(n)\) 表示最小素因子。

把不超过 \(z\) 的素数按区间

\[
z^{2^{-j-1}}<p\le z^{2^{-j}}
\]

分组。每组只展开到 \(J\) 个不同素因子的容斥。

所得除数权支持不超过

\[
z^{2J}=N^{\delta/2}.
\]

与 \(H_D\) 相乘后，支持不超过

\[
DN^{\delta/2}=N^{1/2-\delta/2}.
\]

截断出错的整数数量为

\[
\ll NL^{-1000+o(1)}.
\]

结合固定阶除数矩及式 (2)，得到

\[
\boxed{
\mathcal T(R_zH_D\log)\ll NL^{-10}.
}
\tag{3}
\]

现在定义集合

\[
\mathcal C=
\left\{
\begin{array}{l|l}
n&
N/L^{400}<n<N,\\
&n\text{ 为平方自由合数},\\
&z<P^-(n)\le P^+(n)\le N/D
\end{array}
\right\}.
\]

对其中的限制有以下理由。

- 若 \(n\) 是足够大的素数，则 \(R_z(n)H_D(n)=1\)。
- 若 \(n=pt\)，且 \(p>N/D\)，则 \(t<D\)，从而
  \[
  H_D(n)=\sum_{a\mid t}\mu(a)=1_{t=1}.
  \]
- 含有不超过 \(z\) 的素因子的整数被 \(R_z\) 排除。
- 真素数幂、剩余非平方自由数和 \(n\le N/L^{400}\) 的贡献均可控制。

最终得到

\[
\boxed{
\left|
\mathcal T(\Lambda)
-\mathcal T(1_{\mathcal C}H_D\log)
\right|
\ll NL^{-10}.
}
\tag{4}
\]

而且式 (4) 对任意模数子集同样成立。

这给出了对原目标的等价归约，全部误差均为 \(o(N)\)。

### 5. 化为均衡因子相关和

**状态：已证。**

对任意 \(n\in\mathcal C\)，取

\[
p=P^-(n).
\]

因为 \(n\) 平方自由，可将含有 \(p\) 和不含有 \(p\) 的除数配对，得到精确恒等式

\[
\boxed{
H_D(n)=
\sum_{\substack{ab=n/p\\a\le D<pa}}\mu(a).
}
\tag{5}
\]

由此写 \(n=pab\)。

当 \(a\ge N^{1/3}\) 时，取

\[
u=a,\qquad v=pb.
\]

其余情形取

\[
u=pa,\qquad v=b.
\]

这两种分组均满足

\[
N^{1/3}\le u\le N^{2/3},
\]

\[
N^{1/3}L^{-400}<v<N^{2/3}.
\]

还有进一步限制。若

\[
p\le N^\gamma,\qquad
0<\gamma<1/6-\delta,
\]

则一定可以选择

\[
N^{1/2-\delta-\gamma}<u\le N^{1/2-\delta}.
\]

剩下的 \(p>N^\gamma\) 情形中，\(n\) 的素因子数量至多为 \(1/\gamma\)。

因此，主要困难已经集中到了具有明确因子结构的相关和。

---

## 三、第一个断点的精确陈述

### 6. 均衡相关和的逐模消去

**状态：断点。**

需要证明存在某个固定的 \(1/2<\beta<1\)，使得对每个充分大的偶数 \(N\) 都有

\[
\boxed{
\begin{aligned}
&\sum_{\substack{
X<q\le N^\beta\\
(q,N)=1
}}
\log q\\
&\quad\cdot
\left|
\sum_{\substack{
pab\in\mathcal C\\
p=P^-(pab)\\
a\le D<pa\\
pab\equiv N\pmod q
}}
\mu(a)\log(pab)\mu(N-pab)
\right|
=o(N).
\end{aligned}
}
\tag{B}
\]

其中可以取 \(X=1\)。

利用本轮另外证明的小模数反演结果，还可以取

\[
\boxed{
X=N^{\xi/\log\log\log N}
}
\]

其中 \(\xi>0\) 为仅依赖于固定参数的充分小常数。

根据式 (4)、式 (5) 及下文的小模数反演，**证明 (B) 即可完成任务书目标。**

目前无法证明 (B)。

### 断点和已取得估计之间的距离

本轮可直接证明的原始量上界为

\[
T(N)\ll_\beta NL^2.
\]

证明只需对逐模素数计数应用初等上界筛，再利用

\[
\sum_{q\le Q}\frac1{\varphi(q)}
\ll\log(2Q).
\]

报告第 7.1 节给出了自含证明。

因而目前这条上界距离目标仍差两个对数幂及趋零因子。

若按二进区间划分模数，记

\[
E(M)=
\sum_{\substack{
M<q\le\min(2M,Q)\\
(q,N)=1
}}
|S_q(\Lambda)|.
\]

对于固定正指数范围内的 \(M\)，有以下量级比较：

| 估计 | 量级 |
|---|---:|
| 本轮直接上界 | \(E(M)\ll N\) |
| 下述条件预印本中较强分支的量级 | \(E(M)\ll N/L^{1/2-\varepsilon}\) |
| 足以直接求和完成原目标的统一估计 | \(E(M)=o(N/L^2)\) |

我实际打开了 [Wren Aquila，Möbius and Liouville on prime complements in arithmetic progressions，Theorem A](https://hexagonmath.org/pdf/2612.00985v1#page=1)。

其式 (J) 在取辅助模数为一、取 Möbius 符号时，对任意平方自由且互素于 \(N\) 的模数子集 \(\mathcal D\subseteq[1,N^\theta]\) 给出条件性估计

\[
\sum_{k\in\mathcal D}
\max_{y<N}
\left|
\sum_{\substack{p\le y\\k\mid N-p}}
\mu(N-p)\log p
\right|
\ll
NL^{-c}\sum_{k\in\mathcal D}\frac1{\varphi(k)}
+NL^{-A}.
\]

其中 \(0<\theta<1\)，\(A>0\) 固定。较强分支允许 \(c<1/2\)，另有仿射行列式论证等条件。

**没有把这些额外条件作为本轮证明输入。**

即使采用这一较强分支的量级，直接加入 \(\log q\) 并对全部模数求和也只得到

\[
T(N)\ll_\varepsilon NL^{3/2+\varepsilon}.
\]

这解释了为什么现有这类消去强度仍不足以完成目标。

---

## 四、其他独立部分成果

### 7. 保留移动端点的 Goldbach 恒等式

**状态：已证，使用 GRH。**

记

\[
G(N)=\sum_{n<N}\Lambda(n)\Lambda(N-n).
\]

本轮得到

\[
\boxed{
\begin{aligned}
G(N)
={}&N\mathfrak S(N)\\
&+\sum_{\substack{2\le q\le N^\beta\\(q,N)=1}}
\mu(q)\log q\,S_q(\Lambda)\\
&+O_\varepsilon(N^{1-\Delta_0+\varepsilon}),
\end{aligned}
}
\tag{6}
\]

其中

\[
\Delta_0=
\frac12\min\left(\beta-\frac12,1-\beta\right)>0,
\]

而

\[
\mathfrak S(N)=
2\prod_{p>2}
\left(1-\frac1{(p-1)^2}\right)
\prod_{\substack{p\mid N\\p>2}}
\frac{p-1}{p-2}.
\]

#### 推导核心

令 \(k=N-n\)，使用

\[
\mu(k)\sum_{q\mid k}\mu(q)\log q
=\mu^2(k)\Lambda(k).
\]

对 \(q>Q\) 的部分换元 \(d=k/q\)，精确得到

\[
\sum_{n<N}\Lambda(n)\mu^2(k)
\sum_{\substack{d\mid k\\d<k/Q}}
\mu(d)\log(k/d).
\]

这里始终保留

\[
\boxed{n<N-Qd}.
\]

展开平方自由指示函数

\[
\mu^2(k)=\sum_{b^2\mid k}\mu(b)
\]

并截在

\[
b\le A=N^{(\beta-1/2)/2}.
\]

对应普通素数分布的模数满足

\[
[d,b^2]\le (N/Q)A^2=\sqrt N.
\]

这样即可用 GRH 下普通等差数列的素数估计处理移动端点。

主项的 Dirichlet 级数为

\[
\frac{G_N(s)}{\zeta(1+s)},
\]

其中

\[
G_N(s)=
\prod_{p\mid N}(1-p^{-1-s})^{-1}
\prod_{p\nmid N}
\left(
1-\frac1{p(p-1)(1-p^{-1-s})}
\right).
\]

在 \(s=0\) 处求导得到

\[
G_N(0)=\mathfrak S(N).
\]

平方因子截断、普通素数分布及级数尾项误差均有幂次节省。

#### 对目标的意义

式 (6) 直接给出

\[
\boxed{
T(N)\ge
|G(N)-N\mathfrak S(N)|
-O_\varepsilon(N^{1-\Delta_0+\varepsilon}).
}
\]

因此任务书的单端点估计若成立，实际上还将推出

\[
G(N)=N\mathfrak S(N)+o(N).
\]

这一结论比只证明充分大偶数存在 Goldbach 表示更强。

同时，将式 (6) 对两个不同的固定指数相减，得到对任何

\[
1/2<\beta_0<\beta_1<1
\]

都有

\[
\sum_{\substack{
N^{\beta_0}<q\le N^{\beta_1}\\
(q,N)=1}}
\mu(q)\log q\,S_q(\Lambda)
\ll N^{1-c}
\]

其中 \(c>0\)。

这是超过平方根区间中的一个已证有符号消去结果。它只控制特定符号 \(\mu(q)\)，仍不能代替任意逐模符号。

### 8. 小除数倍数和的幂次节省

**状态：已证，使用 GRH。**

令

\[
U_q=\mu(q)S_q(\Lambda).
\]

由于非平方自由的 \(q\) 对应的内和自动为零，因此

\[
|U_q|=|S_q(\Lambda)|.
\]

取

\[
0<\eta<\beta-\frac12,\qquad H=N^\eta.
\]

定义

\[
F_h=\sum_{\substack{
q\le Q,\ h\mid q\\
(q,N)=1}}
U_q.
\]

这里允许 \(q=1\)。

则

\[
\boxed{
\sum_{h\le H}|F_h|
\ll_\varepsilon
N^{1-\Delta+\varepsilon},
}
\tag{7}
\]

其中

\[
\Delta=
\frac12\min\left(
\beta-\frac12-\eta,1-\beta
\right).
\]

证明的基础恒等式是

\[
\mu(k)
\sum_{\substack{q\mid k\\h\mid q}}\mu(q)
=
\mu^2(k)1_{k=h}.
\]

计算大模数尾部时，对应普通等差数列模数变为

\[
[hd,b^2].
\]

取

\[
A=N^{(\beta-1/2-\eta)/2},
\]

仍有

\[
H(N/Q)A^2=\sqrt N.
\]

主项中 \(1/\zeta(1+s)\) 在 \(s=0\) 的零点产生消去，从而得到式 (7)。

这意味着原扭曲和对一整类小除数型对偶权已经具有一致幂次节省。

### 9. 无额外对数损失的小模数反演

**状态：已证，使用 GRH。**

由式 (7) 可以严格证明存在固定的 \(\xi>0\)，使得取

\[
X=N^{\xi/\log\log\log N}
\]

时，

\[
\boxed{
T_{q\le X}
\ll_{\beta,\eta}
T_{X<q\le Q}+O(NL^{-10}).
}
\tag{8}
\]

两边都保留原始 \(\log q\) 权和逐项绝对值。

因此

\[
T_{X<q\le Q}=o(N)
\quad\Longrightarrow\quad
T(N)=o(N).
\]

本轮证明没有要求右边再提供固定的对数幂节省。

#### 证明方法

将平方自由模数的素因子按

\[
N^{2^{-j-1}}<p\le N^{2^{-j}}
\]

分组。

利用 Chebyshev 多项式构造低次数插值核，使

\[
P(0)=1,
\]

并使正整数点上的误差满足

\[
\binom{m+l}{l}|P(m)|
\le e^{-3d}.
\]

对小模数上的插值矩阵再作一次求逆，保证插值精确。

经 Newton 展开，得到

\[
g(r)=\sum_{\substack{h\mid r\\h\le H}}b_h,
\qquad
|b_h|\le 2L3^{\omega(h)}.
\]

构造满足：

- 对 \(r\le X\)，精确实现要求的任意符号权。
- 对大部分 \(r>X\)，有 \(|g(r)|\le3\log r\)。
- 剩余模数通过 Rankin 估计给出 \(O(NL^{-10})\) 的总误差。

最后应用式 (7)，完成式 (8)。

**仍未证明可以把 \(X\) 提高到某个固定正幂 \(N^\xi\) 并继续保持无损反演。**

### 10. 原估计还蕴含一族线性 Goldbach 渐近式

**状态：已证的必要条件。**

对于平方自由且 \((h,N)=1\) 的 \(h\)，定义

\[
G_h(N)=
\sum_{\substack{n+hp=N\\p\ {\rm prime}}}
\Lambda(n)\log p.
\]

对任意固定

\[
0<\alpha<\eta<\beta-\frac12,
\]

原目标如果成立，则必有

\[
\boxed{
\sum_{\substack{
N^\alpha\le h\le N^\eta\\
h\ {\rm prime},\ (h,N)=1}}
\left|
G_h(N)-\frac{N\mathfrak S(Nh)}h
\right|
=o(N).
}
\]

证明通过带 \(\log q\) 的倍数和恒等式，再利用

\[
\sum_{h\mid q}
\prod_{p\mid h}\frac{\log p}{L}
=
\prod_{p\mid q}
\left(1+\frac{\log p}{L}\right)
\le e.
\]

这里仍然固定每一个 \(N\)。

这进一步说明了任务要求的绝对值估计所包含的算术信息。

---

## 五、一个定量方法障碍

### 11. 短除数近似后逐项取模必然损失

**状态：已证，使用 GRH。**

考虑任意近似函数

\[
F(n)=
\sum_{\substack{r\mid n\\r\le\sqrt N}}
(b_r+c_r\log n),
\]

其中系数一致满足

\[
|b_r|+|c_r|\le N^{o(1)}.
\]

定义模数集合

\[
\mathcal I=
\left\{
N^{1/16}<q\le N^{1/8}:
(q,N)=1,\ \mu^2(q)=1
\right\}.
\]

则有下界

\[
\boxed{
\begin{aligned}
&\sum_{q\in\mathcal I}\log q
\sum_{\substack{n<N\\q\mid N-n}}
|\Lambda(n)-F(n)|\,|\mu(N-n)|\\
&\qquad\gg
NL^2\frac{\varphi(N)}N.
\end{aligned}
}
\tag{9}
\]

特别对 \(N=2^k\)，右边为

\[
\gg NL^2.
\]

#### 证明要点

使用模至多一的测试函数 \(-\mu(n)\)。

因为

\[
-\mu(n)\Lambda(n)
\]

恰好只留下素数上的 \(\log p\)，素数项可以用 GRH 下普通等差数列估计计算主项。

对 \(F\) 部分，展开 \(\mu^2(N-n)\)，截断平方因子至

\[
b\le N^{1/16}.
\]

利用第 1 步的 Möbius 特征和界，得到总误差

\[
\ll
N^{1/8+1/16+o(1)}
\sum_{r\le\sqrt N}\sqrt{N/r}
+N^{15/16+o(1)}
\ll N^{15/16+o(1)}.
\]

素数部分的主项为

\[
N\sum_{q\in\mathcal I}
\frac{\log q}{q}
\prod_{p\nmid qN}
\left(1-\frac1{p(p-1)}\right).
\]

由于 \(N\) 为偶数，局部乘积有绝对正常数下界。再计算平方自由且互素于 \(N\) 的模数密度，即得式 (9)。

**这个下界排除了一条具体路线。** 即使能控制所有短除数权，也不能靠对 \(\Lambda-F\) 逐项取绝对值来完成原任务。

它没有证明 \(T(N)\) 本身具有这一量级的下界，因而不能作为原猜想的反例。

---

## 六、文献核对

以下只列实际打开并与本报告有关的来源。

| 来源 | 实际核对内容 | 本轮使用方式 |
|---|---|---|
| [Huang–Li，arXiv:2005.03811v2](https://arxiv.org/pdf/2005.03811#page=4) | 第 4 页扭曲 EH 假设及定理 1 | 核对原始量词与中心项，未采用其猜想 |
| [Moya，Zenodo 21939906](https://zenodo.org/records/21939906) | 记录页及摘要中指出的移动端点 | 独立重新推导 |
| [Ernvall-Hytönen–Palojärvi，定理 3](https://arxiv.org/pdf/2003.01925#page=2) | \(m\ge3,x\ge2,(a,m)=1\)，假设模 \(m\) 及各约数 GRH 的显式 \(\psi\) 误差 | 核对普通素数分布输入 |
| [Soundararajan，Partial sums of the Möbius function](https://arxiv.org/pdf/0705.0723#page=1) | 首页式 (1)，RH 推出 \(M(x)\ll_\varepsilon x^{1/2+\varepsilon}\) | 核对 Möbius 和输入 |
| [Cantarini，arXiv:2607.09110v2](https://arxiv.org/pdf/2607.09110#page=1) | 对加法参数的加权平均，以及额外零点条件 | 不作为证明输入 |
| [Aquila，Hexagon 2612.00985v1](https://hexagonmath.org/pdf/2612.00985v1#page=1) | Theorem A 的适用范围、条件及对数节省指数 | 仅比较量级 |

**Moya 的 PDF 附件未能打开。** 我实际读取了 Zenodo 记录页及摘要，因此没有把未读的正文定理作为证明依据。

Huang–Li 原文的扭曲 EH 含中心项、全部既约剩余类及前缀最大值。本轮始终直接处理任务书指定的单端点量。

没有使用 EH、Chowla、pair correlation、Ratios、零点单性或负矩猜想作为已证输入。

---

## 七、有限计算与复核

使用指定的 Python 环境，在工作目录内进行内存计算。

| 检验项目 | 次数 | 结果 |
|---|---:|---|
| 互补因子换元及移动端点 | 66,735 | 全部通过 |
| 最小素因子配对恒等式 | 928,800 | 全部通过 |

检验覆盖 \(1\le k\le1750\) 的有关除数条件，以及 \(2\le n\le1750\) 的所有平方自由数和全部整数截断点 \(1\le D\le n\)。

这些计算用于排查恒等式、符号和严格不等号错误。没有用数值趋势代替渐近证明。

---

## 八、部分成果汇总

本轮最值得保留的证明结果为

\[
\boxed{
\mathcal T(F\log)
\ll_\varepsilon
N^{1/2+\varepsilon}(R+\sqrt Q)
}
\]

及

\[
\boxed{
\big|
\mathcal T(\Lambda)-
\mathcal T(1_{\mathcal C}H_D\log)
\big|
\ll NL^{-10}
}
\]

以及小模数反演

\[
\boxed{
T_{q\le N^{\xi/\log\log\log N}}
\ll
T_{q>N^{\xi/\log\log\log N}}
+O(NL^{-10}).
}
\]

最后一个公式右侧的模数仍以 \(N^\beta\) 为上限。

三者合并后，原问题可以集中到式 (B)。该断点已经同时满足以下限制：

- 保留原始 \(\mu(N-n)\)。
- 保留逐模绝对值。
- 保留每一个充分大的偶数 \(N\)。
- 可以排除一段增长快于任意固定对数幂的小模数。
- 内变量只需考虑平方自由合数。
- 所有素因子均大于指定的 \(z\)，且不超过 \(N^{1/2+\delta}\)。
- 可以分解成两个长度在 \(N^{1/3}L^{-400}\) 至 \(N^{2/3}\) 之间的因子。

**尚缺的关键步骤是这些均衡因子与反射 Möbius 序列之间，在任意逐模符号下达到 \(o(N)\) 总量的消去。**

本轮没有解决这一点，也不主张上述部分结果具有已经确认的文献优先权。

---

## 九、创建的全部文件

共创建 **1 个文件**。

| 文件 | 内容 |
|---|---|
| [HLB_report.md](./HLB_report.md) | 中文完整研究稿，包含八节推导、式 (I)–(X)、精确断点 (B)、误差计算和来源核对 |

完整路径：

`G:\Projects\Ai For Math - Claude\work\goldbach-pure\wsHLB\HLB_report.md`

Python 核验通过内存执行，没有创建额外脚本或数据文件。

**最终判定：未闭合。已取得严格的部分归约及方法障碍结果，不能据此宣称证明了任务书目标或强 Goldbach 猜想。**