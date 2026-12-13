# T3G4｜从函数域的独立单值群，到固定 \(N\) 的奇偶特征零点混合矩

## 一、结论摘要

本次只提交一个想法。

**用函数域中两个独立的对称群说明奇偶性信息的来源，再在整数端构造一个模 \(N\) 的偶、奇 Dirichlet 特征之间的零点混合矩，直接检测粗补数上的 Möbius 符号。**

获得了以下结果。

| 项目 | 结果 |
|---|---|
| 函数域中的奇偶性来源 | 两端分裂域的几何单值群为 \(S_n\times S_n\)，符号表示在两个因子上独立 |
| 粗多项式是否破坏机制 | 不破坏。粗筛引入的符号偏差可以精确计算，并得到阶乘衰减 |
| 固定整数 \(N\) 的对应物 | 模 \(N\) 的奇偶特征差，乘以粗 Möbius Dirichlet 多项式和微观零点统计 |
| 与 \(D_z\) 的关系 | 给出一个充分条件，满足它即可证明 \(D_z=o(M)\) |
| 已能证明的范围 | 零点检验的傅里叶支撑严格小于 1 时有幂次节省，支撑恰好到 1 时有任意对数节省 |
| 越过支撑 1 后 | 对固定 \(N\)，除至多 \(O(L^6)\) 个乘法余类外，可以证明所需估计 |
| HA2 阴性对照 | 在本题更高的粗筛阈值下，首块仍产生 \(\asymp N/\log z\) 的正偏差，足以击穿目标 |
| 尚未解决 | 证明指定乘法余类 \(-1\bmod N\) 不属于例外集 |

**没有证明强哥德巴赫猜想。** 真正缺失的是一个固定模数、指定奇偶扭曲、越过傅里叶支撑 1 的混合零点估计。下面给出其明确形式、已证明的部分及阴性检查。

---

# 二、想法一：独立单值群的整数对应物

## 1. 一句话

将函数域中“两个独立 Frobenius 置换的符号正交性”，转化为整数中“模 \(N\) 的偶、奇特征零点统计与粗 Möbius 多项式之间的正交性”，利用 \(\chi(-1)\) 精确锁定反射 \(m+r=N\)。

## 2. 入场表

| 入场项 | 内容 |
|---|---|
| 打哪个缺口 | 直接控制全部 \(B_{j,z}\)，给出 \(D_z=o(M)\) 的充分条件，因此也足以控制合并和 |
| 奇偶性信息从哪里来 | 真 \(-L'/L\) 的全域显式公式、真 \(\mu\) 的 Euler 乘积，以及 \(\chi(-1)\) 对两个特征族的区分。HA2 没有对应的全域显式公式 |
| 六种阴性模型 | U、Selberg、反射权、星形、HA2 均在真 \(\Lambda\) 的零点展开处失去适用性。双端着色还破坏了真 Möbius 逆 Euler 乘积。详见第六节 |
| 阳性对照 | 重现函数域大 \(q\) 下的粗筛符号相消，证明整数端支撑不超过 1 的混合零点估计，以及固定 \(N\) 下几乎全部乘法余类的对应估计 |
| 首个可检验目标 | 对固定 \(N\)，计算下面定义的 \(\mathcal A_N(-1)\)。目标为 \(L^{-2-\varepsilon}\)，HA2 对照至少为 \(\gg \mathfrak S(N)/(L\log z)\) |

---

# 三、函数域端：奇偶性究竟来自哪里

## 第一步　两个独立的对称群

**[已知，出处：函数域素数对的几何单值群方法、函数域 Chebotarev 定理。以下给出本题所需的推导。]**

为避免小特征下的判别式特殊现象，先取

\[
n\ge 4,\qquad \operatorname{char}\mathbb F_q>n.
\]

固定一个非零多项式 \(A(t)\)，次数小于 \(n\)。考虑两个首一多项式

\[
F(t),\qquad F(t)-A(t),
\]

其中 \(F\) 遍历所有次数为 \(n\) 的首一多项式。

这与研究 \(F\) 和 \(A-F\) 的因子分解等价，因为乘以非零常数不改变不可约因子的次数。

将

\[
F(t)=F_0(t)+T
\]

写成常数项参数 \(T\) 与其余系数。

对于一般的 \(F_0\)，可以要求：

1. \(F_0\) 的临界点均为单根。
2. \(F_0\) 的临界值彼此不同。
3. \(F_0-A\) 也满足上述两个条件。
4. 两组有限临界值互不相交。

第四个条件值得强调。若两组临界值相撞，则存在 \(u,v\) 满足

\[
F_0'(u)=0,\qquad F_0'(v)=A'(v),
\]

\[
F_0(u)-F_0(v)=-A(v).
\]

当 \(u\ne v\) 时，这对系数给出三个独立的线性约束，而 \(u,v\) 只有两个自由参数。通过 Hermite 插值可知，坏集合落在真代数子簇中。

当 \(u=v\) 时，必须有

\[
A(u)=A'(u)=0.
\]

这样的 \(u\) 只有有限多个，对应的坏条件同样是正余维的。

因此，对固定 \(n\)，坏纤维占比为 \(O_n(q^{-1})\)。

在好纤维上，每个覆盖的有限分歧惯性群由换位生成，几何单值群分别是 \(S_n\)。

两个分裂域的公共子扩张只能在无穷远处分歧。由于当前特征假设保证驯分歧，射影直线上不存在仅在一个点驯分歧的非平凡几何覆盖。

于是两个分裂域几何线性无交，得到

\[
\boxed{
G_{\mathrm{geom}}=S_n\times S_n.
}
\]

固定次数为 \(n\) 的目标多项式也可以处理，只需先固定两端非零且相容的首项系数，再分别首一化。两端共享的参数经过非零线性缩放，仍可使用同样的分歧点分离论证。

### 这一步为什么携带奇偶性

对平方自由多项式，设 \(\sigma_F\) 是 Frobenius 对根的置换，则

\[
\mu(F)=(-1)^n\operatorname{sgn}(\sigma_F).
\]

同时，

\[
F\text{ 不可约}
\iff
\sigma_F\text{ 是一个 }n\text{-循环}.
\]

因此，二元哥德巴赫所需的信息对应联合分布中的两个独立事件：

\[
\sigma_F\in C_n,\qquad \sigma_{F-A}\in C_n.
\]

若联合群仅为

\[
\left\{
(\sigma,\tau)\in S_n^2:
\operatorname{sgn}(\sigma)=\operatorname{sgn}(\tau)
\right\},
\]

则两个边际分布仍可能分别完全均匀，但联合奇偶性已经发生根本变化。

这恰好对应任务书提出的影子问题。

**真正提供奇偶性信息的是直积单值群。** Chebotarev 或 Lang–Weil 将这个代数事实转化为可计数的均匀分布。上同调估计负责控制误差。

对任意固定有界类函数 \(U,V\)，得到

\[
\frac1{q^n}\sum_F
U(\sigma_F)V(\sigma_{F-A})
=
\mathbb E_{S_n}U\cdot\mathbb E_{S_n}V
+O_{n,U,V}(q^{-1/2}).
\]

特别地，

\[
\#\{F:F,F-A\text{ 均不可约}\}
=
\frac{q^n}{n^2}+O_n(q^{n-1/2}).
\]

这里是固定 \(n\)、\(q\to\infty\) 的结论。

---

## 第二步　粗筛后，符号偏差可以精确计算

**[新，需证；本步在下文完成证明。]**

令

\[
s=\lfloor0.35n^{4/5}\rfloor.
\]

这是按次数进行的粗筛类比。这里不把 \(n\) 与 \(n\log q\) 混用。

对一个置换 \(\sigma\)，定义

\[
R_s(\sigma)
=
\mathbf 1_{\{\text{所有循环长度}>s\}}.
\]

定义三个量：

\[
u_m=\mathbb E_{S_m}R_s,
\]

\[
v_m=
\mathbb E_{S_m}
\left[
(-1)^{\#\mathrm{cycles}}R_s
\right],
\]

以及

\[
a_m=
\mathbb P_{S_m}
(\text{所有循环长度}\le s).
\]

由置换循环指数公式，

\[
\sum_{m\ge0}a_m x^m
=
\exp\left(\sum_{k\le s}\frac{x^k}{k}\right).
\]

另一方面，带符号的粗置换生成函数为

\[
\begin{aligned}
\sum_{m\ge0}v_m x^m
&=
\exp\left(-\sum_{k>s}\frac{x^k}{k}\right)\\
&=
(1-x)\exp\left(\sum_{k\le s}\frac{x^k}{k}\right).
\end{aligned}
\]

所以

\[
v_m=a_m-a_{m-1}.
\]

对生成函数求导，还得到递推式

\[
ma_m=\sum_{k=1}^{s}a_{m-k},
\]

约定负下标为零。

相邻两式相减，得到精确恒等式

\[
\boxed{
v_m=-\frac{a_{m-s-1}}m
\qquad(m>s).
}
\]

这说明粗筛确实会引入一个负的 Möbius 偏差，但偏差完全由短循环置换的概率控制。

由于 \(a_m\) 单调不增，

\[
a_m\le \frac{s}{m}a_{m-s}.
\]

反复迭代可得

\[
a_m\le \frac1{\lfloor m/s\rfloor!}.
\]

因而

\[
\boxed{
|v_m|
\le
\frac1{m\lfloor(m-s-1)/s\rfloor!}.
}
\]

对于本题要求的长因子

\[
m\ge (1/2+h)n,
\]

有

\[
\frac ms\gg_h n^{1/5}.
\]

由 Stirling 公式，

\[
|v_m|
\le
\frac1m\exp(-c_hn^{1/5}\log n).
\]

### 加上 \(H_j\) 仍然成立

令

\[
H_{j,s}(\sigma)
=
\sum_{\substack{D\text{ 为循环子集}\\
\deg D\in I_j}}
(-1)^{\#D}
f\left(\frac{\deg D}{n}\right).
\]

在平方自由情形，有

\[
\mu(r)\mu(d)=\mu(b),\qquad r=db.
\]

由置换的标号组合分解，

\[
\mathbb E_{S_n}
\left[
\mu(r)R_s(r)H_{j,s}(r)
\right]
=
\sum_{k\in I_j}
f(k/n)u_kv_{n-k}.
\]

其中 \(u_k\) 对应被选中的粗因子 \(d\)，\(v_{n-k}\) 对应剩余长因子 \(b\)。

由于 \(u_k\le1\)，并且 \(f\) 的支撑保证 \(n-k\ge(1/2+h)n\)，得到

\[
\sum_j
\left|
\mathbb E_{S_n}
[\mu(r)R_s(r)H_{j,s}(r)]
\right|
\ll_h
\exp(-c_hn^{1/5}\log n).
\]

再使用第一步的直积 Chebotarev，取素数端权重

\[
w_q(F)=n\mathbf1_{F\ \mathrm{不可约}},
\]

得到

\[
\boxed{
D_{s,\mathbb F_q[t]}
\ll_h
q^n\exp(-c_hn^{1/5}\log n)
+
O_{n,h}(q^{n-1/2}).
}
\]

其自然主项尺度为

\[
M_q\asymp\frac{q^n}{n}.
\]

所以在先取 \(q\to\infty\)、再取 \(n\to\infty\) 的意义下，

\[
D_{s,\mathbb F_q[t]}=o(M_q).
\]

### 本步给整数端的启示

粗筛并没有消灭符号表示。

它改变了符号表示的均值，但这个均值本身很小。真正困难的是证明素数端不会选择性地偏向粗数中的某一种符号。

这给出了一个明确分工：

- 单端粗 Möbius 均值可以单独解决。
- 两端之间的带符号相关需要额外的联合结构。
- 函数域中的联合结构正是 \(S_n\times S_n\)。

---

# 四、整数端：把反射写成奇偶特征差

## 第三步　先解决整数端的单端符号偏差

**[已知，出处：Möbius 反演、Mertens 函数估计、Rankin 方法。以下给出应用。]**

记

\[
R_z(n)=\mathbf1_{P^-(n)>z}.
\]

定义

\[
\mu_{z,N}(n)
=
\mu(n)R_z(n)\mathbf1_{(n,N)=1}.
\]

令 \(\mathcal P_0\) 是所有不超过 \(z\) 的素数以及所有整除 \(N\) 的素数的并集。

则

\[
\sum_{n\ge1}\frac{\mu_{z,N}(n)}{n^s}
=
\frac1{\zeta(s)}
\prod_{p\in\mathcal P_0}(1-p^{-s})^{-1}.
\]

因此有精确卷积

\[
\sum_{b\le x}\mu_{z,N}(b)
=
\sum_{\substack{u\le x\\p\mid u\Rightarrow p\in\mathcal P_0}}
\mathcal M(x/u),
\]

其中

\[
\mathcal M(y)=\sum_{n\le y}\mu(n).
\]

在 GRH 输入下可使用

\[
\mathcal M(y)\ll_\varepsilon y^{1/2+\varepsilon}.
\]

将 \(u\) 在 \(x^{1/2}\) 处分开。

小 \(u\) 部分直接由 Mertens 估计控制。

大 \(u\) 部分令

\[
\delta=\frac1{\log z}.
\]

利用 Rankin 方法，

\[
\sum_{\substack{u>x^{1/2}\\p\mid u\Rightarrow p\in\mathcal P_0}}
\frac1u
\le
x^{-\delta/2}
\prod_{p\in\mathcal P_0}
(1-p^{-1+\delta})^{-1}.
\]

而

\[
\prod_{p\in\mathcal P_0}
(1-p^{-1+\delta})^{-1}
\ll \log z.
\]

其中 \(p\mid N,\ p>z\) 的附加贡献为 \(1+o(1)\)。

于是对于

\[
x\ge N^{1/2+h}/2,
\]

有

\[
\boxed{
\sum_{b\le x}\mu_{z,N}(b)
\ll_h
x\exp(-c_hL^{1/5}).
}
\]

这就是整数端与第二步相对应的粗 Möbius 单端估计。

定义

\[
c_j(r)=
\mu(r)R_z(r)H_j(r)
\mathbf1_{N/2<r<N}.
\]

展开 \(H_j\)，利用上述估计和部分求和，可以得到

\[
\boxed{
\sum_j
\left|
\sum_{(r,N)=1}c_j(r)
\right|
\ll_h
N\exp(-c'_hL^{1/5}).
}
\tag{1}
\]

展开时删去 \((d,b)>1\) 的代价至多为

\[
\ll
\sum_{p>z}\sum_{\substack{db<N\\p\mid d,\ p\mid b}}1
\ll \frac{NL}{z}.
\]

所以它不会影响 (1)。

**结论是主特征方向已经足够小。** 剩余障碍全部集中在非主特征与反射的相关性中。

---

## 第四步　一个精确锁定 \(N\) 的谱表示

**[新，需证；以下完成约化。]**

这一部分是本方案的核心。

取

\[
\mathcal X_N=\{\chi\bmod N\},
\]

并定义

\[
Y_j(\chi)
=
\frac1{\sqrt N}
\sum_r c_j(r)\overline{\chi(r)}.
\]

对可逆的 \(m,r\bmod N\)，有

\[
\frac1{\varphi(N)}
\sum_{\chi\bmod N}
\chi(-1)\chi(m)\overline{\chi(r)}
=
\mathbf1_{m+r\equiv0\bmod N}.
\]

由于

\[
0<m<N/2,\qquad N/2<r<N,
\]

右端严格等于

\[
\mathbf1_{m+r=N}.
\]

所以这个表示没有对 \(N\) 进行平均，也没有引入其他反射点。

更重要的是，

\[
\chi(-1)=
\begin{cases}
1,&\chi\text{ 偶},\\
-1,&\chi\text{ 奇}.
\end{cases}
\]

因此，所需的信息恰好是偶、奇两个特征族之间的带符号差。

需要说明，这个奇偶性与 Möbius 奇偶性属于不同对象。前者负责锁定反射，后者由 \(Y_j\) 携带。真正要证明的是它们与素数零点信息之间的联合正交性。

### 4.1 构造微观零点统计

取一个固定偶实函数

\[
\psi\in C_c^\infty(\mathbb R),
\]

满足

\[
\psi(u)=1\quad(|u|\le1),
\]

\[
\operatorname{supp}\psi\subset[-9/8,9/8].
\]

记

\[
K(x)=\frac1{2\pi}\int_{\mathbb R}\psi(v)e^{ivx}\,dv.
\]

对非主特征 \(\chi\bmod N\)，定义

\[
\boxed{
Z_\chi(t)=
-\frac1L
\sum_{n\ge2}
\frac{\Lambda(n)}{\sqrt n}
\psi\left(\frac{\log n}{L}\right)
\left(
\chi(n)n^{-it}
+
\overline{\chi(n)}n^{it}
\right).
}
\tag{2}
\]

这是一个有限和，长度至多为 \(N^{9/8}\)。

设 \(\chi^*\) 是诱导 \(\chi\) 的本原特征，导子为 \(q_\chi\)，奇偶参数为 \(\kappa_\chi\)。

在 GRH 下，由 Dirichlet \(L\) 函数显式公式，

\[
\begin{aligned}
Z_\chi(t)
={}&
2\pi\sum_{\gamma_{\chi^*}}
K\bigl(L(t-\gamma_{\chi^*})\bigr)\\
&-
\int_{\mathbb R}
K\bigl(L(t-u)\bigr)
\left[
\log\frac{q_\chi}{\pi}
+
\Re\frac{\Gamma'}{\Gamma}
\left(
\frac{1/2+\kappa_\chi+iu}{2}
\right)
\right]du\\
&+\mathcal R_\chi(t).
\end{aligned}
\tag{3}
\]

其中 \(\mathcal R_\chi\) 是将本原特征换回模 \(N\) 特征所产生的有限 Euler 因子修正，明确为

\[
\begin{aligned}
\mathcal R_\chi(t)
={}&
\frac1L
\sum_{\substack{p\mid N\\p\nmid q_\chi}}
\sum_{k\ge1}
\frac{\log p}{p^{k/2}}
\psi\left(\frac{k\log p}{L}\right)\\
&\quad\cdot
\left(
\chi^*(p^k)p^{-ikt}
+
\overline{\chi^*(p^k)}p^{ikt}
\right).
\end{aligned}
\]

这个修正有一致界 \(O(1)\)。

因此 (2) 可以完全解释为尺度 \(1/L\) 上的中心化零点统计，加上已知的局部修正。

没有使用任何比 GRH 更强的零点分布定理。

### 4.2 定义真正需要的混合矩

对任意 \(a\in(\mathbb Z/N\mathbb Z)^\times\)，定义

\[
\boxed{
F_{j,N}(a,t)=
\frac1{\varphi(N)}
\sum_{\substack{\chi\bmod N\\\chi\ne\chi_0}}
\chi(a)Y_j(\chi)Z_\chi(t).
}
\tag{4}
\]

特殊点 \(a=-1\) 满足

\[
F_{j,N}(-1,t)
=
\frac1{\varphi(N)}
\left(
\sum_{\chi\ \mathrm{偶}}Y_jZ_\chi
-
\sum_{\chi\ \mathrm{奇}}Y_jZ_\chi
\right),
\]

其中主特征已删去。

这是本次建议研究的数学对象。

它同时使用了：

- 全部粗长因子的真实 Möbius 符号。
- 全部非主特征的真实 \(L\) 函数零点。
- 精确反射所指定的奇偶特征差。
- 未经小素数标记的完整补数集合。

### 4.3 从混合矩推出 \(D_z\)

取光滑截断 \(V_L(x)\)，满足

\[
0\le V_L\le1,
\]

\[
V_L(x)=1\quad(0<x\le 1/2-L^{-6}),
\]

\[
V_L(x)=0\quad(x\ge1/2).
\]

定义

\[
\widehat V_L(t)
=
\int_0^\infty V_L(x)x^{-1/2+it}\,dx
\]

以及

\[
W_L(t)=\frac1{2\pi}|\widehat V_L(t)|.
\]

通过分部积分，

\[
W_L(t)\ll
\frac1{1+|t|}
\left(1+\frac{|t|}{L^6}\right)^{-2},
\]

从而

\[
\int_{\mathbb R}W_L(t)\,dt\ll\log L.
\]

最后定义

\[
\boxed{
\mathcal A_N(a)
=
\sum_j
\int_{\mathbb R}
W_L(t)|F_{j,N}(a,t)|\,dt.
}
\tag{5}
\]

由 Mellin 反演，

\[
\frac1{2\pi}
\int_{\mathbb R}
\widehat V_L(t)N^{it}n^{-it}\,dt
=
\sqrt{\frac nN}V_L(n/N).
\]

而另一个方向满足

\[
\frac1{2\pi}
\int_{\mathbb R}
\widehat V_L(t)N^{it}n^{it}\,dt
=
\frac1{\sqrt{nN}}V_L(1/(nN))
\]

需要特别处理。

这里存在一个容易漏掉的点。由于上述截断在零附近恒为 1，第二个方向**并不会自动消失**。

为此，将 \(V_L\) 再乘一个下端截断，使它还满足

\[
V_L(x)=0\quad(x\le L^{-6}),
\]

\[
V_L(x)=1
\quad
(2L^{-6}\le x\le1/2-L^{-6}).
\]

新的 Mellin 变换仍满足前面的 \(W_L\) 界。

这时，对所有 \(n\ge2\)，

\[
V_L(1/(nN))=0.
\]

因此第二个方向严格消失。

利用 \(\psi=1\) 在 \([-1,1]\) 上成立，得到

\[
\begin{aligned}
&\frac1{2\pi}
\int_{\mathbb R}
\widehat V_L(t)N^{it}Z_\chi(t)\,dt\\
&\qquad=
-\frac1{L\sqrt N}
\sum_m\Lambda(m)\chi(m)V_L(m/N).
\end{aligned}
\tag{6}
\]

将 (6) 代入 (4)，再用特征正交性，有

\[
\boxed{
D_z
\le
NL\,\mathcal A_N(-1)+o(N/L).
}
\tag{7}
\]

各项误差如下。

| 误差 | 估计 |
|---|---:|
| 将 \(w\) 换成 \(\Lambda\) 的素数幂 | \(N^{1/2+o(1)}\) |
| 非可逆的素数 \(m\mid N\) | \(N^{o(1)}\) |
| 两个长度为 \(O(NL^{-6})\) 的端点区间 | \(O(NL^{-4}+\sqrt N L)\) |
| 主特征 | \(O_h(N\exp(-c_hL^{1/5}))\) |

端点误差使用

\[
\sum_j|c_j(r)|\le \tau(r)
\]

以及初等短区间除数和上界

\[
\sum_{x<n\le x+H}\tau(n)
\ll H\log N+\sqrt N.
\]

因此，由

\[
M=\frac{\mathfrak S(N)N}{2L},
\]

得到精确的充分条件

\[
\boxed{
\frac{D_z}{M}
\le
\frac{2L^2}{\mathfrak S(N)}
\mathcal A_N(-1)+o(1).
}
\tag{8}
\]

若能证明

\[
\mathcal A_N(-1)
\le
\left(\frac14-\eta\right)
\frac{\mathfrak S(N)}{L^2}
\]

对某个固定 \(\eta>0\) 成立，则

\[
D_z\le M/2
\]

对充分大的 \(N\) 成立。

更方便的研究目标是

\[
\boxed{
\mathcal A_N(-1)\ll L^{-2-\varepsilon}.
}
\tag{Z}
\]

它直接推出

\[
D_z=o(M).
\]

---

# 五、这个零点目标已经能证明到哪里

## 第五步　支撑 1 是可严格验证的分界

**[新，需证；本步给出证明。]**

暂时将 (2) 中的 \(\psi\) 换成任意固定的光滑偶函数 \(\psi_\sigma\)，其支撑满足

\[
\operatorname{supp}\psi_\sigma
\subset[-\sigma,\sigma].
\]

记对应的混合矩为 \(F_{j,N}^{(\sigma)}\)。

### 情形 A：\(\sigma<1\)

由特征正交性，两条分支分别对应

\[
r\equiv an\pmod N
\]

和

\[
rn\equiv a\pmod N.
\]

在 \(n<N\) 的范围内，每一条分支均为单射对应。

对 \(n\asymp X\) 作二进制分块，使用

\[
\sum_j|c_j(r)|\le\tau(r),
\]

以及

\[
\sum_{r<N}\tau(r)^4\ll NL^{15},
\]

由 Hölder 不等式得到

\[
\begin{aligned}
\sum_j|F_{j,N,X}^{(\sigma)}(a,t)|
&\ll
\frac1{\sqrt{NX}}
X^{3/4}(NL^{15})^{1/4}\\
&\ll
L^{15/4}(X/N)^{1/4}.
\end{aligned}
\]

这里 \(\Lambda(n)/L\ll1\)，且已经将主特征的小贡献单独删去。

由于

\[
X\le N^\sigma,
\]

对各块求和得到

\[
\boxed{
\sup_{a,t}
\sum_j
|F_{j,N}^{(\sigma)}(a,t)|
\ll
L^4N^{-(1-\sigma)/4}
+
O_A(L^{-A}).
}
\tag{9}
\]

因此在固定 \(\sigma<1\) 时，得到远超所需的对数节省。

### 情形 B：\(\sigma=1\)

对于固定的

\[
\psi_1\in C_c^\infty([-1,1]),
\]

光滑性保证它在端点 1 无限阶消失。

将 \(n\) 分成两部分。

第一部分

\[
n\le N\exp(-\sqrt L)
\]

由前面的 Hölder 估计得到

\[
\ll L^4e^{-\sqrt L/4}.
\]

第二部分

\[
N\exp(-\sqrt L)<n\le N
\]

对任意 \(B>0\)，有

\[
\left|
\psi_1\left(\frac{\log n}{L}\right)
\right|
\ll_B L^{-B/2}.
\]

取充分大的 \(B\)，得到

\[
\boxed{
\sup_{a,t}
\sum_j|F_{j,N}^{(1)}(a,t)|
\ll_A L^{-A}
\quad\text{对任意固定 }A>0.
}
\tag{10}
\]

### 为什么这个结果还不能解决问题

要通过 (6) 恢复长度 \(\asymp N\) 的素数和，需要

\[
\psi\left(\frac{\log m}{L}\right)=1
\]

一直保持到

\[
\frac{\log m}{L}
=
1-\frac{O(1)}L.
\]

固定的光滑支撑 \([-1,1]\) 在这里已经极小。

因此 (10) 无法直接恢复目标。

真正需要的检验函数必须在 1 附近保持非零，并且越过 1。

这解释了为什么大量低支撑零点统计即使能证明任意对数精度，也没有抓到二元哥德巴赫的奇偶性信息。

另外，(9) 和 (10) 基本只用了稀疏对应和除数上界。类似的估计可以被多种影子通过。

**所以低支撑结果只是阳性技术校验，不能充当突破奇偶障碍的证据。**

---

## 第六步　固定 \(N\)，越过 1 后仍可控制几乎所有乘法余类

**[新，需证；本步给出证明。]**

重新使用支撑到 \(9/8\) 的原始 \(\psi\)。

先估计 \(Y_j\) 的总能量。

由特征正交性，

\[
\frac1{\varphi(N)}
\sum_{\chi\bmod N}|Y_j(\chi)|^2
=
\frac1N
\sum_{(r,N)=1}|c_j(r)|^2.
\]

由于

\[
\sum_j|c_j(r)|^2
\le
\mu^2(r)R_z(r)4^{\omega(r)},
\]

只需估计

\[
\sum_{\substack{N/2<r<N\\P^-(r)>z}}
\mu^2(r)4^{\omega(r)}.
\]

对平方自由 \(r\) 使用

\[
\log r=\sum_{p\mid r}\log p,
\]

配合 Chebyshev 上界，可得

\[
\begin{aligned}
&\sum_{N/2<r<N}
\mu^2(r)R_z(r)4^{\omega(r)}\\
&\quad\ll
\frac NL
\prod_{z<p\le N}
\left(1+\frac4p\right)\\
&\quad\ll
\frac NL
\left(\frac L{\log z}\right)^4.
\end{aligned}
\]

代入

\[
\log z=0.35L^{4/5},
\]

得到

\[
\boxed{
\sum_j
\frac1{\varphi(N)}
\sum_\chi|Y_j(\chi)|^2
\ll L^{-1/5}.
}
\tag{11}
\]

二进制块数为 \(O(L)\)，因此

\[
\boxed{
\sum_j
\left(
\frac1{\varphi(N)}
\sum_\chi|Y_j(\chi)|^2
\right)^{1/2}
\ll L^{2/5}.
}
\tag{12}
\]

### 使用 GRH 能提供的零点上界

由显式公式 (3) 和标准单位区间零点计数，

\[
|Z_\chi(t)|
\ll L+\log(2+|t|).
\]

同时，由 \(K\) 的快速衰减和尺度 \(1/L\)，有

\[
\int_\mathbb R W_L(t)|Z_\chi(t)|\,dt
\ll\log L,
\]

以及

\[
\int_\mathbb R W_L(t)|Z_\chi(t)|^2\,dt
\ll L\log L.
\tag{13}
\]

这里不需要零点间距猜想、GUE 或任何高阶零点统计。

由乘法群上的 Parseval，

\[
\boxed{
\sum_{a\in(\mathbb Z/N\mathbb Z)^\times}
|F_{j,N}(a,t)|^2
=
\frac1{\varphi(N)}
\sum_{\chi\ne\chi_0}
|Y_j(\chi)|^2|Z_\chi(t)|^2.
}
\tag{14}
\]

将 (12)、(13)、(14) 结合，利用 Minkowski 与 Cauchy–Schwarz，

\[
\begin{aligned}
\left(\sum_a\mathcal A_N(a)^2\right)^{1/2}
&\ll
L^{1/2}\log L
\sum_j
\left(
\frac1{\varphi(N)}
\sum_\chi |Y_j(\chi)|^2
\right)^{1/2}\\
&\ll L^{9/10}\log L.
\end{aligned}
\]

因此得到

\[
\boxed{
\sum_a\mathcal A_N(a)^2
\ll L^{9/5}(\log L)^2.
}
\tag{15}
\]

这可以直接转化成例外集上界。

取

\[
\varepsilon=\frac1{20},
\]

则

\[
\begin{aligned}
\#\left\{
a:\mathcal A_N(a)>L^{-2-1/20}
\right\}
&\ll
L^{9/5+4+1/10}(\log L)^2\\
&\ll L^6.
\end{aligned}
\]

即

\[
\boxed{
\mathcal A_N(a)\le L^{-2-1/20}
\quad
\text{对除至多 }O(L^6)\text{ 个 }a\text{ 外的全部可逆余类成立。}
}
\tag{16}
\]

### 这个结果的价值和局限

这是对每个固定 \(N\) 的结论。

没有对 \(N\) 本身取平均，也不需要假设模数族上的零点独立性。

然而，目标余类具有特殊的代数性质：

\[
a=-1,\qquad a^2=1.
\]

它是二阶元素，并精确编码反射。

普通 Parseval 不提供任何机制，保证这个特殊元素不会进入那 \(O(L^6)\) 个例外中。

这就是本方案剩余的集中障碍。

---

## 第七步　最脆弱的一步：排除指定的二阶元素

**[猜测；本方案唯一尚未解决的核心输入。]**

提出以下特定混合零点命题。

### 固定反射的混合零点猜测

对充分大偶数 \(N\)，取前面固定的 \(\psi\)、\(V_L\) 及粗 Möbius 多项式 \(Y_j\)。

存在绝对常数 \(\varepsilon>0\)，使得

\[
\boxed{
\sum_j
\int_{\mathbb R}W_L(t)
\left|
\frac1{\varphi(N)}
\sum_{\chi\ne\chi_0}
\chi(-1)Y_j(\chi)Z_\chi(t)
\right|dt
\ll L^{-2-\varepsilon}.
}
\tag{Z}
\]

需要研究的具体数学对象是

\[
\sum_{\chi\ \mathrm{偶}}
Y_j(\chi)
\sum_{\gamma_{\chi^*}}
K(L(t-\gamma_{\chi^*}))
\]

与对应奇特征之和的差，并保留显式公式中的导子项、Gamma 项和非本原修正。

这个命题比原问题强，因为它在进行 Mellin 反演之前就对频率 \(t\) 取了绝对值。

它也有比较明确的结构意义。

函数域中，直积单值群能够保证两个不同对象上的非平凡表示之间不存在共同不变量。整数端的 (Z) 可以理解为要求真实 \(L\) 函数零点族与粗 Möbius 多项式之间，不存在集中在反射元素上的异常相关。

目前没有证明这种独立性。

尤其不能从 GRH 的零点实部条件直接推出它。

---

# 六、六个阴性模型逐一检查

## 1. U 模型

令

\[
w_U(m)=2\mathbf1_U(m)\log m.
\]

它可以具有任务书所述的极强等差数列分布。

但在第四步的 (2)–(3) 处失效。

对任意素数 \(p\)，

\[
w_U(p)\in\{0,2\log p\},
\]

而真 Dirichlet 对数导数给出的系数是

\[
\Lambda(p)=\log p.
\]

不存在使用原来的 Dirichlet \(L\) 函数零点、同时产生 \(w_U\) 系数的同一显式公式。

此外，U 模型的零配对满足

\[
\sum_m w_U(m)\mathbf1_{\mathbb P}(N-m)=0.
\]

在任务书给出的主项及中段误差可以转移到 U 的条件下，它将迫使

\[
D_{z,U}\ge (1-o(1)-O(h^{3/2-\sqrt2}))M.
\]

这里的转移来自其 \(N^{1/4}\) 级余类误差与

\[
d\le N^{1/2-h}
\]

的余量。粗筛条件可用截断容斥处理。

因此，若将真实零点统计偷换成由 U 系数构成的有限 Dirichlet 多项式，目标 (Z) 也应失败。

本方案依赖的输入恰好是 U 没有保留的全域系数刚性。

---

## 2. Selberg 假素数 \(1+\lambda(m)\)

它的 Dirichlet 级数为

\[
\sum_{m\ge1}\frac{1+\lambda(m)}{m^s}
=
\zeta(s)+\frac{\zeta(2s)}{\zeta(s)}.
\]

扭曲后，对应级数为

\[
L(s,\chi)+\frac{L(2s,\chi^2)}{L(s,\chi)}.
\]

它与

\[
-\frac{L'}{L}(s,\chi)
\]

具有不同的极点留数结构和不同的素数幂系数。

特别是

\[
1+\lambda(p)=0.
\]

因此，它不能通过第四步的显式公式身份检验。

**具体失效位置为 (2)–(3)。**

这里没有声称已经证明这个假权的每一个粗分块必然违反 (Z)。已证明的是产生 (Z) 的真实零点展开不适用于它。

---

## 3. 反射权 \(1-\lambda(m)\lambda(N-m)\)

这个模型的问题更直接。

其系数依赖同一个固定反射点 \(N\)，并显式包含 \(N-m\)。

它不具有真 \(\Lambda\) 的 Euler 对数导数恒等式。

在素数处，

\[
1-\lambda(p)\lambda(N-p)
=
1+\lambda(N-p),
\]

其取值为 0 或 2，完全允许根据补数符号产生偏置。

因此它可以在 (4) 的 \(\chi(-1)\) 方向预置相关性。

**具体失效位置为第四步的 (3)，以及第七步要求的指定反射正交性。**

---

## 4. 双端着色影子

双端着色将

\[
\mu(r)
\]

换成

\[
\nu_c(r)=\mu^2(r)-c(r)(\mu^2(r)-\mu(r)).
\]

在素数处，

\[
\nu_c(p)=1-2c(p).
\]

由于 \(c(p)\in\{0,2\}\)，有

\[
\nu_c(p)\in\{1,-3\},
\]

而真 Möbius 函数满足

\[
\mu(p)=-1.
\]

因此第三步使用的身份

\[
\sum_n\frac{\mu(n)}{n^s}=\frac1{\zeta(s)}
\]

已经失效。

更深一层，平方自由情形下的分解

\[
\mu(d)\mu(db)=\mu(b)
\]

也不再对替代符号成立。

所以即使人为保留素数端的部分统计，仍不能保留本方案的 \(Y_j\) 结构。

任务书给出的

\[
D'\ge3M/4
\]

说明如果它同时通过主特征小量及目标混合矩估计，就会与这一已知下界冲突。

**具体失效位置为第三步和第四步两端。**

---

## 5. 星形加权模型

星形权重可以保持普通配对数，甚至保持强余类分布，却在

\[
p+kq=N
\]

的不同 \(k\) 上制造系统偏置。

本方案保留完整的 \(j\) 分块，并在 (5) 中先进行各块绝对值求和，因此可以检测这种偏置。

设其权重为 \(w_\star\)。

若把 (2) 中的 \(\Lambda(n)\) 换成 \(w_\star(n)\)，仍然可以形式上定义有限多项式，也仍然具有 Mellin 反演。

但是，其系数已经没有真实 Dirichlet \(L\) 函数的显式公式。

另一方面，若该模型确实满足任务书给出的分块失败，而主特征仍由 (1) 控制，那么 (7) 立即迫使相应的 \(\mathcal A_{N,\star}(-1)\) 超过所需阈值。

**具体失效位置为第四步的真实零点展开和第七步的分块混合矩。**

这一点也说明，要求 \(D_z\) 的确比只要求合并和更强。

---

## 6. HA2 零素数影子

这是最重要的阴性检查。

任务书中的 HA2 使用较低阈值

\[
z_0=\exp(\sqrt L).
\]

记

\[
V(y)=\prod_{p\le y}\left(1-\frac1p\right),
\]

\[
b_r=V(z_0)^{-1}R_{z_0}(N-r),
\]

\[
a_r=b_r(1+\mu(r)R_{z_0}(r)).
\]

本题使用

\[
z=\exp(0.35L^{4/5}),
\]

因此充分大的 \(N\) 下有

\[
z>z_0.
\]

在 \(R_z(r)=1\) 的集合上，

\[
R_{z_0}(r)=1,
\]

从而

\[
a_r\mu(r)R_z(r)
=
b_rR_z(r)(\mu(r)+\mu^2(r)).
\]

第一块 \(d=1\) 满足

\[
H_0(r)=f(0)=\frac12
\]

（取任务书规定的充分小固定 \(h\)）。

所以

\[
B_{0,z}^{HA2}
=
\frac12
\sum_{N/2<r<N}
b_rR_z(r)(\mu(r)+\mu^2(r)).
\tag{17}
\]

### 无符号项

双重粗筛的局部密度为：

- \(p\le z_0,\ p\nmid N\) 时，排除两个余类。
- \(p\le z_0,\ p\mid N\) 时，排除一个余类。
- \(z_0<p\le z\) 时，只排除 \(r\equiv0\bmod p\)。

因此

\[
\begin{aligned}
&\sum_{N/2<r<N}b_rR_z(r)\mu^2(r)\\
&\quad\sim
\frac N2
V(z_0)^{-1}
\prod_{\substack{p\le z_0\\p\nmid N}}
\left(1-\frac2p\right)
\prod_{\substack{p\le z_0\\p\mid N}}
\left(1-\frac1p\right)
\prod_{z_0<p\le z}
\left(1-\frac1p\right)\\
&\quad\sim
\frac N2\mathfrak S(N)V(z).
\end{aligned}
\tag{18}
\]

上述渐近可以通过截断容斥获得。

取截断阶数 \(C\log L\)，所有出现的模数至多为

\[
z^{C\log L}=N^{o(1)}.
\]

取充分大固定 \(C\)，则容斥尾部可以控制到任意指定的对数精度。平方因子的代价为

\[
\ll \frac{N\sqrt L}{z}.
\]

### 带符号项

剩余项为

\[
S_\mu=
V(z_0)^{-1}
\sum_{N/2<r<N}
R_{z_0}(N-r)R_z(r)\mu(r).
\]

对 \(R_{z_0}(N-r)\) 作同样的截断容斥。

每个出现的模数满足

\[
e\le z_0^{C\log L}=N^{o(1)}.
\]

在 \((e,N)=1\) 的情形，使用特征正交性和 GRH 下扭曲 Mertens 估计，再按第三步进行光滑因子卷积，可以得到

\[
\sum_{\substack{N/2<r<N\\r\equiv N\bmod e}}
R_z(r)\mu(r)
\ll
N^{1/2+o(1)}
+
\frac Ne\exp(-cL^{1/5}).
\]

这里大光滑因子尾项可直接在余类中计数，得到 \(N/e\) 型主界及 \(N^{1/2+o(1)}\) 型余项。

对于 \((e,N)>1\)，粗筛使相应项为零。

合计后得到

\[
S_\mu=o(N/\log z).
\]

因此 (17)–(18) 给出

\[
\boxed{
B_{0,z}^{HA2}
\sim
\frac{e^{-\gamma}}4
\mathfrak S(N)\frac N{\log z}.
}
\tag{19}
\]

尤其，

\[
\boxed{
\frac{|B_{0,z}^{HA2}|}{M}
\sim
\frac{e^{-\gamma}}2\frac L{\log z}
=
\frac{e^{-\gamma}}{0.70}L^{1/5}.
}
\tag{20}
\]

这个量趋于无穷。

也就是说，HA2 即使面对本题更高的粗筛阈值，仍然会在首块产生远大于 \(M\) 的正偏差。

若将 (2) 的真素数系数替换为 HA2 对应的系数，再定义相同的有限多项式混合矩，那么由同样的 Mellin 反演，

\[
\boxed{
\mathcal A_{N,HA2}(-1)
\gg
\frac{\mathfrak S(N)}{L\log z}.
}
\tag{21}
\]

它比目标尺度 \(\mathfrak S(N)L^{-2}\) 大约多出

\[
\frac L{\log z}\asymp L^{1/5}.
\]

这是一个定量阴性对照。

HA2 保存普通除数统计，也保存某些小素数标记位置，但它没有保留真实 \(L\) 函数的全域零点展开。

---

# 七、离目标多远

## 1. 参数距离

定义归一化诊断量

\[
\boxed{
\mathcal Q_N(a)=
\frac{2L^2}{\mathfrak S(N)}
\mathcal A_N(a).
}
\]

则

\[
\frac{D_z}{M}\le\mathcal Q_N(-1)+o(1).
\]

| 状态 | 估计 |
|---|---|
| 足够完成任务书目标 | \(\mathcal Q_N(-1)\le1/2-\eta\) |
| 建议攻克的强目标 | \(\mathcal Q_N(-1)=o(1)\) |
| HA2 首块强制下界 | \(\mathcal Q_{N,HA2}(-1)\gg L^{1/5}\) |
| 固定支撑 \(\sigma<1\) | 可证明任意对数节省 |
| 固定光滑支撑到 1 | 可证明任意对数节省 |
| 支撑到 \(9/8\)，一般乘法余类 | 除 \(O(L^6)\) 个余类外达到 \(L^{-2-1/20}\) 的未归一化目标 |
| 指定余类 \(-1\) | 尚无达到要求的非平凡一致界 |

单纯使用第六步的零点绝对值估计和 (12)，最多得到

\[
\mathcal A_N(-1)\ll L^{2/5}\log L.
\]

相比所需的 \(L^{-2-\varepsilon}\)，还差大约

\[
L^{12/5+\varepsilon}\log L.
\]

这是逐点界的真实距离。

虽然典型余类比目标好得多，但不能将典型余类结果当成指定余类结果。

---

## 2. 首个可检验目标

建议先研究首块

\[
Y_0(\chi)=
\frac1{2\sqrt N}
\sum_{\substack{N/2<r<N\\P^-(r)>z}}
\mu(r)\overline{\chi(r)}.
\]

定义

\[
\mathcal Q_{0,N}(a)
=
\frac{2L^2}{\mathfrak S(N)}
\int_{\mathbb R}
W_L(t)|F_{0,N}(a,t)|\,dt.
\]

只需通过有限 Dirichlet 多项式 (2) 计算，即可得到这个量。数值检验不需要逐个求出所有 Dirichlet \(L\) 函数零点。

建议对照组如下。

| 对照组 | 应观察的信号 |
|---|---|
| 真 \(\Lambda\)，随机可逆余类 \(a\) | 大部分极小，受 (15)–(16) 支持 |
| 真 \(\Lambda\)，\(a=-1\) | 如果明显偏离随机余类，需要寻找特殊反射相关 |
| HA2，\(a=-1\) | 归一化首块至少出现 \(L^{1/5}\) 级增长 |
| U，\(a=-1\) | 合并后的各块绝对值应阻止其通过目标 |
| 双端着色，\(a=-1\) | 主特征小量或非主特征混合矩至少一项失败 |
| 固定 \(\sigma<1\) 的检验函数 | 真权与多种假权都应出现很小的值，作为程序正确性对照 |

### 成功信号

在跨越支撑 1 的检验中，真实素数端的 \(-1\) 余类不显示持续的异常放大，而 HA2 在同一位置显著放大。

最理想的理论进展是将 (15) 强化为一个能够识别二阶元素的带符号矩估计。

### 失败信号

如果真实 \(\Lambda\) 在 Mellin 反演之前的绝对积分

\[
\mathcal A_N(-1)
\]

持续显著大于 \(\mathfrak S(N)L^{-2}\)，但实际 \(D_z/M\) 仍很小，则说明本方案在 \(t\) 方向过早取绝对值，丢失了必要的频率间相消。

此时应回到较弱的命题

\[
\sum_j
\left|
\frac1{2\pi}
\int_{\mathbb R}
\widehat V_L(t)N^{it}F_{j,N}(-1,t)\,dt
\right|
\ll
\frac{\mathfrak S(N)}{L^2}.
\]

但这个弱化形式与原始分块问题已经非常接近，研究价值低于 (Z)。

本次没有运行数值实验，以上是真实可检验的判据和理论对照值，没有将预测写作实测结果。

---

# 八、是否落入任务书禁止的标记方法

没有。

本方案从开始到结束使用

\[
Y_j(\chi)
=
\frac1{\sqrt N}
\sum_r
\mu(r)R_z(r)H_j(r)\overline{\chi(r)}.
\]

没有将补数划分为命中标记与未命中标记两类，也没有对未命中的素数补数取绝对值。

特别是，对任意粗素数 \(r>N/2\)，第一块保留

\[
c_0(r)=-\frac12.
\]

这些项完整地进入混合零点统计。

因此，素数补数的负号本身参与相消。

本方案的困难也恰恰在于必须处理这些项，不能通过删去它们来取得表面上的对数节省。

---

# 九、最终判断

函数域类比给出了一个比较明确的答案。

**粗筛本身不会破坏奇偶性信息。** 在函数域中，粗筛后的符号均值还有精确公式

\[
\boxed{
v_m=-\frac{a_{m-s-1}}m.
}
\]

其偏差具有阶乘级衰减。

整数中也存在对应的单端粗 Möbius 估计

\[
\sum_{b\le x}\mu(b)R_z(b)\mathbf1_{(b,N)=1}
\ll
x\exp(-cL^{1/5}).
\]

两个世界之间真正缺失的对应物，是能够保证两端联合独立性的结构。

本次提出的最具体候选是

\[
\boxed{
\frac1{\varphi(N)}
\sum_{\chi\ne\chi_0}
\chi(-1)
\left(
\frac1{\sqrt N}
\sum_r\mu(r)R_z(r)H_j(r)\overline{\chi(r)}
\right)
Z_\chi(t).
}
\]

它具有三个值得保留的性质。

1. 精确适用于单个固定 \(N\)。
2. 使用了 HA2 没有保留的真实全域零点结构。
3. 已经能证明跨越支撑 1 后，除多对数个乘法余类外，全部余类达到所需精度。

但是，**从“只有多对数个例外”推进到“指定的反射元素 \(-1\) 不是例外”，仍然是实质性的未解难题。**

我建议将这个问题作为函数域方向后续研究的具体节点。单纯继续提高普通余类均方精度，或者继续证明支撑小于 1 的零点统计，均不足以解决它。

---

# 十、覆盖说明

## 实际核过的材料

本次严格遵循任务书的自足要求及禁止对外动作的限制。

实际打开并阅读的文件只有：

- `G:\Projects\Ai For Math - Claude\work\goldbach-l6\深攻\briefs\T3G4.md`

没有读取其他会话的输出，没有读取 `.env`、密钥或 `.git` 内容，没有访问外部网站。

## 凭记忆使用的标准理论

以下内容来自已有数学知识，本次没有打开原始文献核查。

- 函数域素数对问题中的几何单值群方法，尤其是 Bary-Soroker 等人的相关工作。
- 函数域 Chebotarev 定理及其 Weil 型误差。
- Lang–Weil 估计。
- 置换循环指数生成函数。
- Dirichlet \(L\) 函数显式公式。
- Dirichlet 特征的标准零点计数。
- GRH 下的扭曲 Mertens 估计。
- Mertens 乘积公式、Rankin 方法及标准除数函数矩估计。

没有核对具体论文的定理编号、页码和常数依赖，因此没有给出未经查阅的精确文献引文。

## 仅按任务书接受的已有结果

以下内容没有独立查阅原文或重新完成全部证明。

- Lü–Wang–Wu、Lichtman、Aquila 的标记方法及其指数限制。
- 任务书中的 LM 约化。
- \(O\sim M\) 和中段误差 \(E\) 的完整证明。
- U、双端着色影子、星形加权模型的既有构造。
- HA2 在原始阈值 \(z_0=\exp(\sqrt L)\) 下的既有性质。
- 任务书提供的数值实验结果。

本文关于函数域粗符号的精确递推、固定反射零点混合矩的约化、低支撑界和乘法余类例外集估计，均为本次推导。它们尚未经过外部同行核验，也没有主张文献首创性。

## 创建文件清单

**未创建任何文件。**

按照任务书要求，全部研究结果、公式、证明骨架、阴性检查及未解决节点均已写在本条最终消息中。