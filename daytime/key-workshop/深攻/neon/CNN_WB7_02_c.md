# 非作者核验：另一家 AI 写的"障碍定理"稿（WB7_02）

你是非作者核验者（埋雷式：主动找错、找漏、找量词错误、找"平均冒充逐点"）。背景：二元哥德巴赫猜想，GRH 作为已证输入。原稿声称证明了一条**障碍定理**：在反射线 m+r=N 上，只用某类混合整除矩（及所列真算术结构）的线性下界证书，无法强制出素数对。请：
1. 逐步核定理的精确陈述：测试类、允许的权（实 / 有理 / 非负）、水平、量词（几乎所有 N 还是每个 N）、误差。
2. 核证明的关键步骤（构造的影子权是否真满足全部所列矩条件、GRH 用在哪、常数与临界指数是否算对）；需要时可以用 Python 做小规模数值检验。
3. 判断这个障碍是否已知（与 Bombieri 渐近筛 / 奇偶原理、Friedlander–Iwaniec《Opera de Cribro》中的奇偶障碍构造对比），以及它比已知结果多了什么。
4. 特别核原稿关于"有理权 / 精确保留两端总对数和即可由唯一分解钉死真素数对"一类陈述（若有）是否成立、意味着什么。
结论：成立 / 有缺口（列出）/ 错。本任务书自足，不需要读任何本地文件。

---- 原稿开始 ----
# WB7_02　反射上接近水平 1 的混合整除矩与分解封闭

**本次得到一条在题设 Dirichlet GRH 下成立的定量障碍定理。没有证明强哥德巴赫猜想，也没有得到逐个偶数的显式阈值。**

主要结果有三点。

1. 对几乎所有偶数，即使保留真实反射 \(m+r=N\)、全部真实素数及其分解，并检验所有最小公倍数满足 \([d,e]\le N^{1-\varepsilon}\) 的混合整除矩，仍存在把全部素数配对权重归零的影子，且检验的总误差有幂次节省。
2. 即使加入对补数端带权对数的**完整 Möbius 反演**，再按整除条件、区间和余类检查反演误差，这个障碍依然成立。
3. 另有一种影子逐项保留所有涉及素数幂的配对，却能使联合 Liouville 符号和向两个方向分别改变近 \(N\)。这给出了第 0.5 关的一个定量反例。

完整研究报告和可复现实验已经写入指定工作目录。

- [结果.md](./结果.md)
- [verify.py](./verify.py)

以下为完整结果。“新”表示本次给出推导，未进行首创性检索。

---

## 一、障碍定理及其量词

令
\[
1\le Y\le X,\qquad X/2<N\le X,
\]
各和取正整数，记
\[
\lambda(n)=(-1)^{\Omega(n)},\qquad
v_N(r)=\lambda(r)\lambda(N-r).
\]

用 \(*\) 表示 Dirichlet 卷积。定义两种分解误差
\[
K_N[z]=\mu*(z_N\log),
\qquad
R_N[z]=z_N\log-\Lambda*z_N.
\]

其中 \(z_N\log\) 是逐点乘积。

若计数权为 \(w_N=1+z_N\)，则
\[
K_N[z]=\mu*(w_N\log)-\Lambda,
\]
\[
R_N[z]=w_N\log-\Lambda*w_N.
\]

定义下面两类检验。\(q\) 是额外的模数，\(I\) 遍历整数区间，\(c\) 遍历模 \(q\) 的余类。令
\[
f\in\{1,\mathbf1_{\mathbb P},\Lambda\}.
\]

第一类为混合整除矩的总误差
\[
\begin{aligned}
B_q^f(z;Y)
={}&\sum_{[d,e]\le Y}\max_{I,c}\\
&\left|
\sum_{\substack{m+r=N,\ d\mid m,\ e\mid r\\
r\in I,\ r\equiv c\pmod q}}
f(m)z_N(r)
\right|.
\end{aligned}
\]

这里 \([d,e]\) 为最小公倍数。

第二类为整除条件下的反演误差
\[
D_q(F;Y)=
\sum_{e\le Y}\max_{I,c}
\left|
\sum_{\substack{1\le r<N,\ e\mid r\\
r\in I,\ r\equiv c\pmod q}}
F_N(r)
\right|.
\]

记
\[
C_q(z;Y)=D_q(K[z];Y).
\]

每个除数对可以各选区间、余类和符号。一次求和共用 \(q\)，可在看到 \(N\) 后选择该模数。两端可互换。

用均方根记号
\[
\|A\|_X=
\left(
\frac1X\sum_{X/2<N\le X}|A_N|^2
\right)^{1/2}.
\]

### 定理

**[新，以下证明]** 在题设 GRH 下，对每个固定的 \(q\le X\) 一致有

\[
\boxed{
\|B_q^f(v;Y)\|_X
\le X^{1+o(1)}(Y/X)^{1/4}
}
\]

以及

\[
\boxed{
\|C_q(v;Y)\|_X
\le X^{1+o(1)}(Y/X)^{1/6}.
}
\tag{1}
\]

进一步允许在看到中心后选择额外模数，有

\[
\boxed{
\left\|
\max_{q\ge1}
\left(
\sum_f B_q^f(v;Y)+C_q(v;Y)
\right)
\right\|_X
\le X^{1+o(1)}(Y/X)^{1/9}.
}
\tag{2}
\]

取
\[
Y=X^{1-\varepsilon},\qquad 0<\varepsilon<1.
\]

除至多
\[
X^{1-\varepsilon/9+o(1)}
\]
个中心外，式 (2) 中被取范数的量至多
\[
X^{1-\varepsilon/18}.
\]

这也覆盖 \(Y=N^{1-\varepsilon}\)。

若要对模数求和，式 (1) 的三角不等式给出 \(q\le Q\) 时多一个 \(Q\) 的界。这里不主张任意范围的 BV 结论。

### 水平 1 处的严格边界

取 \(Y=N,q=1,d=1\)。

每个
\[
N/2<e<N
\]
只选中 \(r=e\)，因此
\[
B_1^1(v;N)\ge
\left\lfloor\frac{N-1}{2}\right\rfloor.
\]

所以这个误差范数在水平 1 处不可能继续有幂次节省。

这确定了幂水平的边界，未确定最佳误差指数。

---

## 二、到强哥德巴赫本体的链条在哪里断开

令
\[
A(n)=\mathbf1_{\mathbb P}(n)\log n,
\]
\[
F_N(r)=A(r)A(N-r),
\qquad
G_N=\sum_{r<N}F_N(r).
\]

使用有序计数，包含对角。

显然
\[
G_N>0
\]
等价于该 \(N\) 有两个素数之和的表示。

对每个 \(N\)，设
\[
w_0(r)=1-v_N(r)\in\{0,2\}.
\]

由于两个素数的 Liouville 符号均为 \(-1\)，有
\[
v_N(r)F_N(r)=F_N(r).
\]

于是
\[
\boxed{\sum_{r<N}w_0(r)F_N(r)=0.}
\]

这里保留了每一个整数、真实反射和真实素数表。

若改用 \(\Lambda(m)\Lambda(r)\)，含有指数至少为 2 的素数幂的项，在两种权下都至多
\[
O(\sqrt X\log^3 X).
\]

因此存在性采用 \(A\) 表述。

### 2.1 精确的线性障碍

取式 (2) 的好中心。

允许用 \(B_q^f\) 内的各个指示函数乘 \(f(m)\)，每个 \((d,e,f)\) 的系数绝对值和至多 1。

还允许每个 \(e\) 加入系数绝对值和至多 1 的函数

\[
\log r
\sum_{ar<N}\mu(a)
\mathbf1_{e\mid ar}
\mathbf1_{ar\in I}
\mathbf1_{ar\equiv c\bmod q}.
\tag{3}
\]

把这一组的线性和称为 \(T_N\)。

由换序，式 (3) 与 \(v_N\) 的内积恰由 \(C_q\) 控制。

允许叠加多组、各选 \(q\)，各组外乘系数的绝对值之和为 \(L\)。系数可依赖 \(N\)。

于是
\[
\left|\sum_r v_N(r)T_N(r)\right|
\le LX^{1-\varepsilon/18}.
\]

因而

\[
\boxed{
\sum_r |F_N(r)-T_N(r)|
\ge G_N-LX^{1-\varepsilon/18}.
}
\tag{4}
\]

若 \(T_N\) 是逐点下界，即
\[
T_N(r)\le F_N(r),
\]
则
\[
\begin{aligned}
\sum_rT_N(r)
&=\sum_rw_0(r)T_N(r)
  +\sum_rv_N(r)T_N(r)\\
&\le LX^{1-\varepsilon/18}.
\end{aligned}
\]

这里用到了
\[
w_0\ge0,\qquad \sum w_0F_N=0.
\]

因此，当 \(L=X^{o(1)}\) 时，这个检验类不能给出正比例配对下界。

在满足 \(G_N\gg X\) 的好中心上，要使绝对误差比零函数减少一个固定比例，必须有
\[
\boxed{L\gg X^{\varepsilon/18}.}
\]

这一结论允许在看到 \(N\) 后调整系数。

### 2.2 确实有许多满足 \(G_N\gg X\) 的好中心

由素数定理，限制两素数在 \((X/4,X/2]\) 内，给出总权
\[
(1/16+o(1))X^2.
\]

这些配对全落在所考虑区间的偶数上。

每个中心至多贡献
\[
X\log^2X.
\]

因此，即使扣除式 (2) 的例外，仍有
\[
\gg X/\log^2X
\]
个好偶数满足 \(G_N\gg X\)。

所以式 (4) 确实在大量真实具有高配对数的中心上产生近乎完整的逼近障碍。

### 2.3 存在性层面的准确范围

如果某个推出正性的判据对所有非负权成立，其输入只要求上述检验与单位权之差在 \(X^{1-\varepsilon/18}\) 内，同时允许相同的真实单边算术表和逐点整数分解，那么 \(w_0\) 直接否定该判据。

对于使用更高精度、精确等式或者对单位计数权另有依赖的论证，式 (4) 只限制下界的量级。

**最脆弱的误用**是把“容许此误差”删掉，或者把几乎所有 \(N\) 换成每个 \(N\)。

因为区间允许取单点，精确的全部测试值本来就能还原每个权重。

---

## 三、GRH 输入与关键倍数平均估计

### 3.1 GRH 的标准推论

**[已知，题设 GRH 的推论]**

对固定
\[
0<\rho<1/4,\qquad \delta>0,
\]
任意模 \(k\) 的特征，包括非本原特征，有

\[
\left|\frac1{L(s,\chi)}\right|
\ll_{\rho,\delta}
(k(2+|t|))^\delta,
\quad
s=\sigma+it,\quad
\sigma\ge1/2+\rho.
\tag{5}
\]

主特征的极点处取倒数的解析延拓。

这里给出一致性的推导。

非主特征取 \(H=L\)，主特征取
\[
H(s)=\frac{s-1}{s+1}L(s,\chi).
\]

在 \(\Re s>1/2\) 内 \(H\) 无零。

边界线 \(\Re s=1\) 使用经典不等式
\[
\zeta(\sigma)^3
|L(\sigma+it,\chi)|^4
|L(\sigma+2it,\chi^2)|\ge1,
\qquad \sigma>1.
\]

其来源是
\[
3+4\cos u+\cos2u\ge0.
\]

剩下的实非主特征在 1 处若为零，则 \(\zeta L\) 在 \(\Re s>0\) 解析，系数非负且在平方数处至少为 1。在 2 展开到 \(1/2\)，非负求和给出发散，矛盾。

以 \(2+it\) 为圆心，在半径 \(3/2-\rho/4\) 内有
\[
\log|H|\ll_\rho\log(3k(2+|t|)).
\]

这由非主特征部分和 \(O(k)\)、主特征的去极点 zeta 函数及有限 Euler 因子得到。

半径 \(1/2\) 上可以选取一致有界的 \(\log H\)。

Borel–Carathéodory 不等式把外界传给半径 \(3/2-\rho/2\) 上的 \(|\log H|\)，再用三圆定理插到半径 \(3/2-\rho\)，得到
\[
|\log H|
\ll_\rho
(\log(3k(2+|t|)))^{\theta_\rho},
\qquad \theta_\rho<1.
\]

这给出式 (5)。右侧远处直接使用 Euler 乘积。

此复分析方法可核对 [A. Simonič，论文引言第 1 页](https://arxiv.org/pdf/2201.10771#page=1)。这里自行处理了小高度和非本原情形。

### 3.2 Möbius 函数的区间估计

设 \(t_0,u,q\) 是正整数，各参数均至多 \(X^{O(1)}\)。对 \(L\ge1\) 和区间 \(J\subset[1,L]\)，有

\[
\sum_{\substack{j\in J,\ (j,u)=1\\
j\equiv c\bmod q}}\mu(t_0j)
\ll X^{o(1)}\sqrt L.
\tag{6}
\]

先去掉
\[
h=(c,q),\qquad j=hn.
\]

若 \(t_0h\) 非平方自由或 \((h,u)>1\)，则和为零。

否则剩余为
\[
\mu(t_0h)\mu(n)
\]
限制 \((n,t_0hu)=1\)。

在可逆类上展开 Dirichlet 特征，系数绝对值和为 1。对应级数为
\[
\frac1{L(s,\chi)}
\prod_{p\mid t_0hu}(1-\chi(p)p^{-s})^{-1}.
\]

在式 (5) 的半平面，有限乘积至多 \(X^{o(1)}\)，因为
\[
O_\rho(1)^{\omega(t_0hu)}=X^{o(1)}.
\]

用半整数截点、充分大固定幂高度的截断 Perron 公式，从 \(1+1/\log X\) 移到 \(1/2+\rho\)。

横边与截断误差可取 \(O(1)\)，竖边为
\[
L^{1/2+\rho}X^{o(1)}.
\]

令 \(\rho\) 任意小得到式 (6)。

截断误差使用 [Montgomery–Vaughan，《Multiplicative Number Theory I》第 5 章推论 5.3](https://personal.science.psu.edu/rcv4/personal/Publications/MNTI/09.0_pp_137_167_Dirichlet_series_II.pdf#page=4)。

第二节所用的素数定理也只需对 \(-\zeta'/\zeta\) 移到 \(3/4\) 并取 1 处留数，去极点部分由上面的对数界和 Cauchy 估计控制。

### 3.3 关键倍数平均引理

**[新，给出证明]**

写
\[
{\rm e}(x)=\exp(2\pi ix),
\]
\(j\sim J\) 表示 \(J\le j<2J\)。

固定光滑函数 \(W\)，在 \([0,1]\) 为 1，在 \([2,\infty)\) 为 0。

对 \(1\le E\le Z\)，成立

\[
\boxed{
\sup_\alpha
\sum_{e\sim E}
\left|
\sum_{e\mid n}
\lambda(n)W(n/Z){\rm e}(\alpha n)
\right|^2
\ll Z^{1+o(1)}
\left(1+\frac{\sqrt Z}{E}\right).
}
\tag{7}
\]

#### 证明

由 Dirichlet 逼近，取
\[
\alpha=\frac ak+\beta,\qquad
(a,k)=1,
\]
满足
\[
k\le\sqrt Z,\qquad
k(1+Z|\beta|)\ll\sqrt Z.
\]

拆分
\[
g=(e,k),\qquad e=gu,\qquad k=gk',
\]
\[
n=ehb,\qquad
h=(n/e,k'),\qquad
l=k'/h.
\]

于是
\[
(u,k')=(b,l)=1.
\]

有理相位化为
\[
{\rm e}(aub/l).
\]

在模 \(l\) 的单位群上展开
\[
{\rm e}(aub/l)
=\sum_{\chi\bmod l}
\gamma_\chi\chi(u)\chi(b),
\]
其中
\[
\sum_\chi|\gamma_\chi|^2=1.
\]

这也包含 \(l=1\)。

**全体素因数的分解**给出
\[
\sum_b\frac{\lambda(b)\chi(b)}{b^s}
=\frac{L(2s,\chi^2)}{L(s,\chi)},
\qquad \Re s>1.
\]

设
\[
M(s)=\int_0^\infty
W(x){\rm e}(\beta Zx)x^{s-1}\,dx.
\]

Mellin 反演后移到
\[
\sigma=1/2+\rho.
\]

固定 \(g,h\) 后，内和的这一部分等于
\[
\lambda(eh)\left(\frac Z{eh}\right)^\sigma
\sum_{\chi\bmod l}
\chi(u)\int_{\mathbb R}b_\chi(t)u^{-it}\,dt,
\]
其中
\[
b_\chi(t)=
\frac{\gamma_\chi}{2\pi}
M(s)\left(\frac Z{gh}\right)^{it}
\frac{L(2s,\chi^2)}{L(s,\chi)}.
\]

由 Mellin–Plancherel，
\[
\int_{\mathbb R}|M(\sigma+it)|^2dt=O_\rho(1).
\]

分部积分任意次给出
\[
|M|\ll_{j,\rho}
(1+Z|\beta|)^j(1+|t|)^{-j}.
\]

可截到
\[
T=Z^\eta(1+Z|\beta|),
\]
尾项任意幂小。

由式 (5)，
\[
\sum_\chi\int_{-T}^T|b_\chi(t)|^2dt
\ll Z^{o(1)}.
\]

下面用混合均方不等式
\[
\begin{aligned}
&\sum_{u\sim U}
\left|\sum_{\chi\bmod l}\chi(u)
\int_{-T}^Tb_\chi(t)u^{-it}dt\right|^2\\
&\quad\ll
(lT+U\log(2+U))
\sum_\chi\int_{-T}^T|b_\chi(t)|^2dt.
\end{aligned}
\]

这个不等式可直接证明。

把算子乘以伴随，特征正交只留下
\[
u\equiv u'\pmod l
\]
的可逆类。

对角至多 \(2lT\)，非对角至多
\[
O\left(\frac{lU}{|u-u'|}\right).
\]

按 \(u'-u=jl\) 求行和，即得所需估计。

代入
\[
U=E/g,\qquad
lT\ll Z^{1/2+\eta}.
\]

前因子平方至多
\[
Z^{2\rho}\frac ZE.
\]

所有 \(g,h\) 的拆分用 Cauchy 合并只损失 \(Z^{o(1)}\)。

让 \(\rho,\eta\) 任意小，即得式 (7)。

**关键在于保留 \(u\) 上的平均。** 如果对每个 \(u\) 先对特征取绝对值，就会丢失这里需要的因子。

---

## 四、从倍数平均到混合整除矩

**[新，证明式 (1) 第一式]**

先在 \(\sum_{N\le X}\) 上证明乘积条件 \(de\le Y\) 的估计。

先取 \(f=1\)，并设
\[
d\sim D,\qquad e\sim E,\qquad D\le E.
\]

固定区间 \(J\) 和模 \(q\) 的类 \(c\)，令
\[
G_{d,J,c}(\alpha)=
\sum_{\substack{m\le X,\ d\mid m\\
m\in J,\ m\equiv c\bmod q}}
\lambda(m){\rm e}(\alpha m).
\]

另一端取式 (7) 内和 \(H_e(\alpha)\)，令 \(Z=X\)。

当 \(N\le X\) 时，乘积的第 \(N\) 个 Fourier 系数就是要估计的和。

对固定 \(N\)，在 \(r\) 上选区间及余类，可以等价地在 \(m\) 上选。

每个区间可以拆成 \(O(\log X)\) 个标准二进区间，各尺度内的区间互不重叠。

对最大值使用 Cauchy，把各尺度、各标准区间和各余类的平方全加起来。

在每个尺度上
\[
\sum_{d\sim D,J,c}
\int_0^1|G_{d,J,c}(\alpha)|^2d\alpha
\ll X.
\]

原因是对于给定的 \(d\)，每项落入唯一的区间与余类。

Parseval 和式 (7) 因而给出
\[
\begin{aligned}
&\sum_{N\le X}\sum_{d\sim D,e\sim E}
\max_{I,c}
\left|
\sum_{\substack{m+r=N,\ d\mid m,\ e\mid r\\
r\in I,\ r\equiv c\bmod q}}
v_N(r)
\right|^2\\
&\qquad\ll
X^{2+o(1)}
\left(1+\frac{\sqrt X}{E}\right).
\end{aligned}
\tag{8}
\]

对 \(d,e\) 求绝对值和再平方，多付 \(O(DE)\)。

因为
\[
DE+\sqrt X D
\le Y+\sqrt{XY},
\]
互换两端并加完二进块，得到平方总和
\[
\ll X^{5/2+o(1)}Y^{1/2}.
\]

### 4.1 从乘积条件加强到最小公倍数条件

置
\[
g=(d,e).
\]

非空的整除条件要求 \(g\mid N\)。

约去 \(g\) 后
\[
\lambda(g)^2=1,
\]
新乘积界为 \(Y/g\)，新尺度为 \(X/g\)。

同余条件要么无解，要么成为模
\[
q/(q,g)
\]
的一个类。

对每个 \(N\) 用 Cauchy，付出
\[
\tau(N)=X^{o(1)}.
\]

再对 \(g\) 求和，只出现收敛级数
\[
\sum_{g\ge1}g^{-3}.
\]

这就证明了最小公倍数版本。

### 4.2 加入真实素数端权重

若
\[
f=\mathbf1_{\mathbb P}\quad\text{或}\quad f=\Lambda,
\]
在 \(d=1\) 时，直接把 \(f\) 放进 \(G\)，只损失对数。

当 \(d>1\) 时，非零项只能来自
\[
m=p\le Y
\]
或者
\[
m=p^j,\qquad j\ge2.
\]

即使计入两端除数重数，也至多为
\[
(Y+\sqrt X)X^{o(1)}.
\]

所以式 (1) 第一式对三种 \(f\) 都成立。

还能在 \(d\le e\) 的半区，将 \(f\) 换成任意预先给定的函数 \(f_{X,d}(m)\)，只要
\[
|f_{X,d}(m)|\le X^{o(1)}.
\]

约去 \(g\) 后，该因子变成
\[
f_{X,gd'}(gm'),
\]
仍可放在式 (8) 的 \(G\) 一端。

另一半区可以对称处理。

这里的例外集可依赖这族函数，不能看完 \(N\) 后任挑函数。

---

## 五、完整 Möbius 反演后再平均

**[新，证明式 (1) 第二式]**

展开
\[
K_N[v](r)=
\sum_{ab=r}\mu(a)v_N(b)\log b.
\]

这里的反射是 \(N-b\)。

若将其换成 \(N-ab\)，就会破坏下述证明。

对于 \(e\mid ab\)，使用唯一分解
\[
t=(a,e),\qquad e=tu,\qquad a=tj,
\]
\[
(j,u)=1,\qquad u\mid b.
\]

分块
\[
b\sim B,\qquad t\sim T,\qquad u\sim U.
\]

令
\[
P=\frac X{BT},\qquad H=\frac BU.
\]

则
\[
PH=\frac X{TU}\ge\frac XY.
\]

非空块有 \(P\ge1,H\ge1/2\)。

对每个块的 \(D_q\) 型总误差做两次不同的估计。

### 5.1 第一种估计

固定 \(t,u,b\)。

条件 \(tjb\) 落在指定区间及模 \(q\) 的类，把 \(j\le P\) 限制在一个区间与一个余类的交集或空集。

应用式 (6)，块贡献至多
\[
\begin{aligned}
X^{o(1)}TU(B/U)\sqrt P
&=X^{1+o(1)}P^{-1/2}.
\end{aligned}
\]

### 5.2 第二种估计

固定 \(t,u,j\)。

把 \(b\) 上的同余条件化成模
\[
q'=q/(q,tj)
\]
的一个类。

令
\[
\begin{aligned}
S_N(B,U;q')=
\sum_{u\sim U}\max_{J,c}
\left|
\sum_{\substack{b\sim B,\ b<N,\ u\mid b\\
b\in J,\ b\equiv c\bmod q'}}
v_N(b)
\right|.
\end{aligned}
\]

把式 (8) 的倍数端尺度改为 \(2B\)，另一端保留 \(X\)。

具体做法是在 \(N-b\) 一端选区间和余类，在 \(b\) 一端使用式 (7) 的
\[
W(b/(2B)).
\]

限制 \(b\sim B\) 并入区间。

所以
\[
\|S(B,U;q')\|_X
\le X^{o(1)}\sqrt{BU+B^{3/2}}.
\]

对 \(\log b\) 分部求和，再对各 \(t,j\) 使用均方范数的三角不等式。

每个 \(t,j\) 只有一个 \(q'\)，与 \(u,N\) 无关。

块的均方根至多
\[
\begin{aligned}
&TPX^{o(1)}\sqrt{BU+B^{3/2}}\\
&\ll X^{1+o(1)}
(H^{-1/2}+B^{-1/4})\\
&\ll X^{1+o(1)}H^{-1/4}.
\end{aligned}
\]

取两界较小者，利用
\[
\min(P^{-1/2},H^{-1/4})
\le(PH)^{-1/6},
\]
加完各块，得到
\[
\boxed{
\|C_q(v;Y)\|_X
\le X^{1+o(1)}(Y/X)^{1/6}.
}
\]

还可以检验
\[
\mu*(w_0\log)-w_0\Lambda.
\]

因为多出的
\[
v_N(r)\Lambda(r)
\]
的 \(D_q\) 由交换两端的 \(B_q^\Lambda\) 控制。

### 5.3 允许任意额外模数

**[新，证明式 (2)]**

对 \(q\le X\)，两种误差逐点都至多
\[
X^{o(1)}\sum_{\ell\le Y}
\left(1+\frac X{[q,\ell]}\right)
\ll X^{o(1)}(Y+X/q).
\]

事实上，固定
\[
\ell=[d,e]
\]
的除数对至多 \(\tau(\ell)^2\) 个。

每次至多选中一个模 \([q,\ell]\) 的类，且
\[
|K_N[v](r)|\le\tau(r)\log X.
\]

再用
\[
\sum_{\ell\le Y}\frac{(q,\ell)}{\ell}
\le\tau(q)(1+\log Y).
\]

当 \(q>X\) 时每次至多一项。

对
\[
q\le Q_0=(X/Y)^{1/9}
\]
使用最大值平方不超过平方和，式 (1) 的界多付 \(\sqrt{Q_0}\)。

对较大的模数使用逐点界。

两者均给出式 (2)。

---

## 六、第 0.5 关——保留全部真素数配对的反例

**[新，第二个影子，仍属同一障碍]**

设
\[
A_0=\exp(\sqrt{\log X}),
\qquad z=32\sqrt{\log X}.
\]

定义
\[
b(n)=
\mathbf1_{n\ge X/A_0}
\mathbf1_{\#\{p\le z:p\mid n\}\ge2}.
\]

取
\[
\Delta_N(r)=b(r)b(N-r)v_N(r),
\]
\[
w_\pm=1\pm\Delta_N.
\]

只要任何一端是素数幂，便有
\[
w_\pm=1.
\]

因此，下列信息逐项保留。

- 所有涉及真实 \(\Lambda\) 支持的行。
- 每一条真素数配对。
- 从这些行计算的 AP、BV、Type I/II、单边谱和边际。

对一般整数边际只主张下面的误差，未保留逐点单位质量。

### 6.1 改权范围接近全部整数

记
\[
M_N=\sum_{r<N}b(r)b(N-r).
\]

则
\[
M_N=(1-o(1))N
\]
一致成立。

事实上
\[
P_z=\prod_{p\le z}p
\le z^z=X^{o(1)}.
\]

在一个完整周期上，小素数整除事件独立。

其计数均值为
\[
\sum_{p\le z}\frac1p\longrightarrow\infty,
\]
方差至多为均值。

因此，具有不足两个不同小素因子的整数比例趋于零。

这里倒数和的发散直接由有限 Euler 乘积支配调和和得到。

丢掉不完整周期和两端短区间仍只损失 \(o(N)\)。

### 6.2 仍能通过哪些检验

\(B_q^1(\Delta;Y)\) 服从式 (1) 第一式的界。

把 \(b\) 的小素因子条件在 \(P_z\) 的除数格上反演成
\[
\sum_{\substack{\ell\mid P_z\\\ell\mid n}}c_\ell,
\qquad |c_\ell|\le\tau(\ell).
\]

两端短区间并入 \(I\)。

新除数为
\[
[d,\ell],\qquad [e,\ell'].
\]

其最小公倍数至多 \(YP_z\)，重数和系数仅付 \(X^{o(1)}\)。

若 \(YP_z>X\)，直接使用平凡界。

其余两种 \(f\) 的误差恒为零。

对 \(K[\Delta],R[\Delta]\) 也有

\[
\begin{aligned}
&\|D_q(K[\Delta];Y)
+D_q(R[\Delta];Y)\|_X\\
&\qquad\le
X^{1+o(1)}(Y/X)^{1/4}.
\end{aligned}
\]

因为
\[
\Delta_N(r/a)\ne0
\]
强制 \(a\le A_0\)，可以直接展开卷积。

固定 \(a\) 后，\(e\) 换成
\[
e/(a,e),
\]
重数至多 \(\tau(a)\)，而 \(q\) 换成
\[
q/(q,a).
\]

分部求和去掉对数，调用 \(B^1\) 即可。

这些量也满足式 (2) 的最大模数界。

### 6.3 可以被改变的量

令
\[
L_N=\sum_{r<N}v_N(r).
\]

精确地有
\[
\sum w_\pm v_N=L_N\pm M_N.
\]

同时
\[
\begin{aligned}
&\sum w_\pm
|\lambda(r)-\lambda(N-r)|^2\\
&\qquad=
2\sum w_\pm-2(L_N\pm M_N).
\end{aligned}
\]

对几乎所有偶数，
\[
L_N=o(N),\qquad
\sum w_\pm=N+o(N).
\]

因此，在完全相同的真素数配对下，后一平方和分别为

\[
\boxed{o(N)}
\]
和
\[
\boxed{(4+o(1))N}.
\]

此外，还成立
\[
\boxed{
\sum_{r<N}|R_N[\Delta](r)|
=(1+o(1))N\log N.
}
\]

证明如下。

第一项 \(\Delta_N\log\) 的绝对和已经有这个量级和首项系数。

卷积项的绝对和至多
\[
N\sum_{a\le A_0}\frac{\Lambda(a)}a
\le2N\log A_0
=o(N\log N).
\]

最后一个不等式可由
\[
\sum_{a\le x}\Lambda(a)\lfloor x/a\rfloor
=\log(\lfloor x\rfloor!)
\]
直接得到。

所以这里举出的平方预算确实能被击穿。

本文在式 (7)、(8) 对中心作均方，目的是证明影子能够通过这些检验。没有使用均方推出逐中心的正性。

---

## 七、两条必要条件和第 0.7 关

### 7.1 精确的分解封闭恒等式

**[已知，直接推导]**

若
\[
n=\prod_pp^{a_p},
\]
则
\[
(\mathbf1*\Lambda)(n)
=\sum_{p\mid n}a_p\log p
=\log n.
\]

由
\[
\mu*\mathbf1=\mathbf1_{n=1}
\]
得到
\[
\mu*\log=\Lambda.
\]

在补数端固定 \(N\)，约定 \(w(1)=1\)。

对 \(1\le r<N\) 上的计数权，下列三个条件等价：

\[
\boxed{
\begin{array}{ll}
\text{(i)} & w\equiv1,\\[2mm]
\text{(ii)}& \mu*(w\log)=\Lambda,\\[2mm]
\text{(iii)}&w\log=\Lambda*w.
\end{array}
}
\tag{9}
\]

第二式卷上 \(\mathbf1\) 即得到
\[
w\log=\log.
\]

第三式写开为
\[
w(r)\log r
=\sum_{d\mid r}\Lambda(d)w(r/d).
\]

右侧只调用真因子 \(r/d<r\) 上的权。

由归纳即得到 \(w\equiv1\)。

尤其要区分下面两条式子。

\[
w(r)\sum_{d\mid r}\Lambda(d)
=w(r)\log r
\]

对任意权都成立。

而

\[
\boxed{
w(r)\log r
=\sum_{d\mid r}\Lambda(d)w(r/d)
}
\]

比较的是不同整数上的权重。

**这就是补数端锁住改权影子的精确恒等式。**

### 7.2 三种指定影子的失效位置

| 影子 | 具体失效步骤 |
|---|---|
| 素数子集 \(U\) | 被删掉的素数 \(p\) 处，\((\mathbf1*\Lambda_U)(p)=0\ne\log p\) |
| \(1+\lambda\) | 即使另行归一化 \(w(1)\)，素数 \(p\) 处的反演差仍为 \(-\log p\) |
| \(1-\lambda(m)\lambda(r)\) | 真整数分解式仍成立，但带权反演在素数 \(p<N\) 处的差为 \(-v_N(p)\log p\ne0\) |

更具体地说：

**素数子集 \(U\)**

若保留真 \(\Lambda\)，在素数上使用
\[
w(p)=2\mathbf1_U(p),
\]
则式 (9) 第二式在 \(p\) 处的差为
\[
(2\mathbf1_U(p)-1)\log p.
\]

这里恰好是全体素数分解缺失的位置。

**\(1+\lambda\)**

在素数处
\[
1+\lambda(p)=0.
\]

故带权反演无法给出真实 \(\Lambda(p)=\log p\)。

**反射权 \(1-\lambda(m)\lambda(r)\)**

在素数 \(p<N\) 处，
\[
K_N[-v](p)=-v_N(p)\log p.
\]

可把 \(m=1\) 或 \(r=1\) 处另置为单位权。

这不影响任何素数对，式 (2) 的误差也只多 \(X^{o(1)}\)。

对于第六节的 \(w_\pm\)，首个改权的整数 \(r_0\) 是合数。

式 (9) 两条卷积等式的差在那里均为
\[
\pm\Delta_N(r_0)\log r_0.
\]

因此，即便所有素数幂行完全真实，补数端改权仍会被逐点分解封闭识别出来。

### 7.3 两条必要条件的回答

**条件一，奇偶信息来自全体素数的分解封闭。**

本次证明具体使用了全体素因数产生的 Euler 乘积
\[
\sum_n\frac{\lambda(n)\chi(n)}{n^s}
=\frac{L(2s,\chi^2)}{L(s,\chi)}
\]
以及
\[
\mathbf1*\Lambda=\log,\qquad
\mu*\log=\Lambda.
\]

补数端则得到式 (9) 的精确锁定条件。

这给出了弱整除检验与真正逐点分解封闭之间的区别。

**条件二，不退化为配对下界本身。**

本次命题是对全部中心的平均误差上界与对偶下界 (4)。

证明使用完整 Euler 乘积、除数伸缩和补数端反演，没有假设任何逐 \(N\) 配对下界，也不要求每个中心都有表示。

因此，该障碍定理本身不循环。

它证明只在所列平均精度上实行分解封闭仍然不够。

尚缺的步骤是把逐点式 (9) 用于有符号的反射估计，并从中得到每个 \(N\) 的存在性。这一步没有完成。

---

## 八、首个可检验目标与实算结果

取
\[
q=1,\qquad
Y=\lfloor X^{3/4}\rfloor.
\]

记
\[
B=B_1^1(v;Y),\qquad C=C_1(v;Y).
\]

### 8.1 计算方法

对每个 \((d,e)\) 解同余条件
\[
m\equiv0\pmod d,\qquad
m\equiv N\pmod e.
\]

沿所得等差数列取前缀和极差，恰好得到任意区间和的绝对值最大值。

对 \(K\) 直接做 Möbius 卷积后同样计算。

程序在
\[
4\le N\le96
\]
将 \(B\) 与直接枚举对照，同时逐点检查
\[
\mathbf1*K_N[v]=v_N\log.
\]

全部通过。

### 8.2 完整区间均方实验

每档取 \((X/2,X]\) 的全部偶数，共计算 1984 个偶数。

下表均方根以该档偶数个数作分母。

| \(X\) | \(Y\) | 偶数个数 | \(\mathrm{rms}(B)/X\) | \(\mathrm{rms}(C)/X\) |
|---:|---:|---:|---:|---:|
| 256 | 64 | 64 | 5.167815 | 6.382253 |
| 512 | 107 | 128 | 5.534844 | 7.401925 |
| 1024 | 181 | 256 | 5.886675 | 8.361735 |
| 2048 | 304 | 512 | 6.061976 | 9.237540 |
| 4096 | 512 | 1024 | 6.209217 | 10.048218 |

**这五档有限规模的归一化误差都在上升，尚未显示渐近节省。**

不能据此声称数值实验已经验证定理的渐近趋势。

### 8.3 较大单点样本

另取 \(X=N\) 的单点样本。

表中 \(P\) 为有序素数对数，\(M=M_N\)，最后一列为
\[
\frac{\sum |R_N[\Delta]|}{N\log N}.
\]

| \(N\) | \(P\) | \(L_N\) | \(B\) | \(C/N\) | \(M\) | 归一化绝对和 |
|---:|---:|---:|---:|---:|---:|---:|
| 1024 | 44 | 43 | 6,754 | 10.887113 | 334 | 0.306337 |
| 4096 | 106 | −85 | 28,606 | 12.694656 | 1,098 | 0.257216 |
| 16384 | 302 | −293 | 119,555 | 13.636440 | 4,548 | 0.269039 |
| 65536 | 870 | −333 | 473,503 | 14.704882 | 20,310 | 0.300569 |
| 262144 | 2,628 | −1,057 | 1,808,206 | 14.994746 | 87,462 | 0.324159 |
| 1048576 | 8,478 | −2,701 | 6,829,350 | 15.503630 | 355,746 | 0.330856 |

在最后一行，即
\[
N=2^{20}=1048576,
\]
得到以下精确结果。

- 原始有序素数配对数为 8478。
- \(w_0\) 将全部 8478 对置零。
- \(w_\pm\) 保留全部涉及素数幂的配对。
- 两种权的联合 Liouville 符号和分别为
  \[
  353045,\qquad -358447.
  \]
- 二者相差
  \[
  \boxed{711492}.
  \]

### 8.4 成功信号与失败信号

对式 (1) 而言，按完整区间继续放大时，两项归一化均方根分别应满足
\[
X^{-1/16+o(1)}
\]
和
\[
X^{-1/24+o(1)}
\]
的上界。

若存在无穷多档超过其中某个界再乘一个固定正幂，应回查对应证明。

目前有限样本没有显示这一渐近节省。单点样本也不能验证均方定理。

数值实验的作用是核对恒等式、影子机制以及实现。

---

## 九、最终判断

本次可以严格排除的推理范围是：

> 在题设 GRH 下，对几乎所有偶数，即使使用接近水平 1 的全部混合整除矩、真实素数端权重、任意区间与额外余类，以及完整 Möbius 反演后的整除平均，只要输入允许本文量化的误差，就仍能容纳一个完全没有正权素数配对的反射影子。

而保留全部真素数配对的另一种影子，又能把联合符号平方预算从 \(o(N)\) 改变到 \((4+o(1))N\)。

最值得保留的结构性结论是下面的逐点恒等式
\[
\boxed{
w(r)\log r
=\sum_{d\mid r}\Lambda(d)w(r/d).
}
\]

它确实能锁死补数端非均匀计数权。

但将它弱化为本文所研究的整除平均，即使水平逼近 1，仍然不足以排除影子。

**本次研究成果是这条定量障碍和相应的反演检验边界。强哥德巴赫本体仍未解决。**

---

## 十、文件与来源

本次仅在指定工作目录创建两个文件。

| 文件 | 内容 |
|---|---|
| [结果.md](./结果.md) | 完整中文研究报告、定理、证明、适用范围和实算结果 |
| [verify.py](./verify.py) | 可复现的整数枚举、卷积检查、完整区间均方及单点实验 |

运行使用 `D:/anaconda/python.exe`，设置 `OMP_NUM_THREADS=1`。

```powershell
$env:OMP_NUM_THREADS='1'
& D:/anaconda/python.exe -B .\verify.py
& D:/anaconda/python.exe -B .\verify.py --blocks
```

文献引用采用实际打开核对的来源。

- [Simonič, Estimates for L-functions in the Critical Strip Under GRH with Effective Applications](https://arxiv.org/pdf/2201.10771) 提供 GRH 下对数估计的复分析方法依据。
- [Montgomery–Vaughan, Multiplicative Number Theory I，第 5 章](https://personal.science.psu.edu/rcv4/personal/Publications/MNTI/09.0_pp_137_167_Dirichlet_series_II.pdf) 提供截断 Perron 公式及其误差估计。

题面所述 \(4\cdot10^{18}\) 数值验证范围和原有影子构造，未另开其原始文献复核。本次障碍证明不依赖这两项。
---- 原稿结束 ----
